"""Preprocessing: crop → rotate → (auto) invert → median denoise → optional CLAHE.

The internal representation is "bright bands on a dark background" in [0, 1].
The original image is never modified; every step works on a copy. The affine
matrix from original pixel coordinates to processed coordinates is kept, so
label positions (given in original pixels) can be compared with detections.
"""

from __future__ import annotations

from dataclasses import dataclass

import cv2
import numpy as np

from digesttwin.image.settings import PreprocessSettings


@dataclass(frozen=True)
class Processed:
    image: np.ndarray  # float32 [0, 1], bright bands on dark background
    inverted: bool
    invert_reason: str
    matrix: np.ndarray  # 2x3 affine: original (x, y) -> processed (x, y)
    settings: PreprocessSettings

    def to_processed(self, x: float, y: float) -> tuple[float, float]:
        px, py = self.matrix @ np.array([x, y, 1.0])
        return float(px), float(py)


def needs_invert(gray: np.ndarray) -> tuple[bool, str]:
    """Light background with dark bands -> invert. Background = median (bands cover a small area)."""
    p1, median, p99 = (float(v) for v in np.percentile(gray, [1, 50, 99]))
    dark_tail, bright_tail = median - p1, p99 - median
    if dark_tail > bright_tail:
        return True, (f"zemin açık (medyan {median:.2f}); koyu uç farkı {dark_tail:.2f} > açık uç farkı "
                      f"{bright_tail:.2f} → koyu bantlar, ters çevrildi")
    return False, (f"zemin koyu (medyan {median:.2f}); açık uç farkı {bright_tail:.2f} ≥ koyu uç farkı "
                   f"{dark_tail:.2f} → açık bantlar, çevrilmedi")


def _crop_box(shape: tuple[int, int], crop: tuple[int, int, int, int] | None) -> tuple[int, int, int, int]:
    h, w = shape
    if crop is None:
        return 0, 0, w, h
    x0, y0, x1, y1 = (int(v) for v in crop)
    x0, x1 = max(0, min(x0, w - 1)), max(1, min(x1, w))
    y0, y1 = max(0, min(y0, h - 1)), max(1, min(y1, h))
    if x1 - x0 < 16 or y1 - y0 < 16:
        return 0, 0, w, h  # invalid crop -> whole image (UI reports it)
    return x0, y0, x1, y1


def preprocess(gray: np.ndarray, settings: PreprocessSettings) -> Processed:
    """Return a processed copy of ``gray`` (float [0, 1]); ``gray`` is not modified."""
    x0, y0, x1, y1 = _crop_box(gray.shape, settings.crop)
    img = gray[y0:y1, x0:x1].astype(np.float32, copy=True)
    shift = np.array([[1.0, 0.0, -x0], [0.0, 1.0, -y0], [0.0, 0.0, 1.0]])
    rot = np.vstack([np.eye(2, 3), [0, 0, 1]])
    if settings.rotate_deg:
        h, w = img.shape
        m = cv2.getRotationMatrix2D((w / 2.0, h / 2.0), float(settings.rotate_deg), 1.0)
        img = cv2.warpAffine(img, m, (w, h), flags=cv2.INTER_LINEAR, borderMode=cv2.BORDER_REPLICATE)
        rot = np.vstack([m, [0, 0, 1]])
    matrix = (rot @ shift)[:2]

    if settings.invert == "auto":
        inverted, reason = needs_invert(img)
    else:
        inverted = settings.invert == "on"
        reason = "elle: ters çevrildi" if inverted else "elle: çevrilmedi"
    if inverted:
        img = 1.0 - img
    if settings.median_ksize:
        img = cv2.medianBlur(img, settings.median_ksize)
    if settings.clahe:
        clahe = cv2.createCLAHE(clipLimit=float(settings.clahe_clip),
                                tileGridSize=(int(settings.clahe_tile), int(settings.clahe_tile)))
        img = clahe.apply(np.clip(img * 65535.0, 0, 65535).astype(np.uint16)).astype(np.float32) / 65535.0
    return Processed(np.clip(img, 0.0, 1.0), inverted, reason, matrix, settings)
