"""Preprocessing: crop → rotate → (optional) gel region → (auto) invert → median denoise → optional CLAHE.

Gel region (``gel_region: auto``): photographs often show the agarose slab on a
darker or lighter surround. The slab is found as a SHARP step in the row and
column median profiles (a gradual ramp is not accepted); everything outside the
slab minus a margin (bright rim, bottom edge) is filled with the slab's
background level, so the slab edge cannot become a lane or a band. If no sharp
step is found, the whole image is used. The inversion decision then uses the
slab pixels only. Clipped (saturated) pixels are marked after inversion, so an
over-exposed bright band (or a fully black dark band) is flagged; bands on them
have unreliable position and intensity (Module 04 warns and marks them).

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
    gel_region: tuple[int, int, int, int] | None = None  # (x0, y0, x1, y1) processed px kept; None = whole image
    region_note: str = ""
    saturated_frac: float = 0.0  # share of clipped pixels inside the region (after inversion: bright = clipped band)
    saturation_mask: np.ndarray | None = None  # bool, processed frame; True = clipped (raw >= level or, inverted, raw <= 1 - level)

    def to_processed(self, x: float, y: float) -> tuple[float, float]:
        px, py = self.matrix @ np.array([x, y, 1.0])
        return float(px), float(py)


def needs_invert(gray: np.ndarray) -> tuple[bool, str]:
    """Dark bands on a light background -> invert.

    The large-scale background (box blur, ~1/10 of the image) is subtracted first, so brightness
    gradients, wells and the slab surround do not decide; then the bright and dark tails of the
    residual are compared: bands are the strongest small features, bright or dark.
    """
    k = max(15, (min(gray.shape) // 10) | 1)
    residual = gray.astype(np.float32) - cv2.blur(gray.astype(np.float32), (k, k))
    low, high = (float(v) for v in np.percentile(residual, [0.5, 99.5]))
    dark_tail, bright_tail = -low, high
    if dark_tail > bright_tail:
        return True, (f"zemin çıkarıldıktan sonra koyu uç {dark_tail:.3f} > açık uç {bright_tail:.3f} "
                      f"→ koyu bantlar, ters çevrildi")
    return False, (f"zemin çıkarıldıktan sonra açık uç {bright_tail:.3f} ≥ koyu uç {dark_tail:.3f} "
                   f"→ açık bantlar, çevrilmedi")


def _edges(profile: np.ndarray, min_contrast: float, steep: int, plateau: float | None = None) -> tuple[int, int, str]:
    """Slab limits [lo, hi) along one axis from a median profile; whole axis if no sharp step.

    ``plateau`` (rule "plato"): the step must lead to a plateau: over the next 2 x ``steep`` px the profile must stay
    at or above this share of the outside->inside contrast. A row of bands across the lanes gives a narrow bump in
    the row profile (it rises and falls back) and is not taken for the slab edge. None = old rule (first crossing).
    """
    n = len(profile)
    p = np.convolve(profile, np.ones(5) / 5.0, mode="same")
    mid = float(np.median(p[n // 4: 3 * n // 4]))
    out: list[int] = []
    notes: list[str] = []
    for side, seq in (("baş", p), ("son", p[::-1])):
        edge_n = max(3, n // 33)
        outside = float(np.median(seq[:edge_n]))
        if abs(mid - outside) < min_contrast:
            out.append(0)
            continue
        frac = (seq - outside) / (mid - outside)  # 0 outside, 1 inside
        lo_i = int(np.argmax(frac > 0.25))
        hi_i = int(np.argmax(frac > 0.75))
        if not (frac > 0.75).any() or hi_i - lo_i > steep:
            out.append(0)
            notes.append(f"{side}: geçiş yumuşak (rampa), kenar sayılmadı")
            continue
        if plateau is not None and float(frac[hi_i:hi_i + 2 * steep].min()) < plateau:
            out.append(0)
            notes.append(f"{side}: geçişten sonra düzey geri düştü (dar tümsek, ör. bir sıra bant), kenar sayılmadı")
            continue
        out.append(hi_i)
    lo, hi = out[0], n - out[1]
    if hi - lo < n // 4:
        return 0, n, "bölge çok dar, bütün eksen kullanıldı"
    return lo, hi, "; ".join(notes)


def find_gel_region(img: np.ndarray, settings: PreprocessSettings) -> tuple[tuple[int, int, int, int] | None, str]:
    """(x0, y0, x1, y1) of the slab interior minus the margin, or None (whole image)."""
    h, w = img.shape
    plateau = settings.gel_plateau_frac if settings.gel_edge_rule == "plato" else None
    x0, x1, nx = _edges(np.median(img, axis=0), settings.gel_min_contrast, max(3, int(w * settings.gel_steep_frac)), plateau)
    y0, y1, ny = _edges(np.median(img, axis=1), settings.gel_min_contrast, max(3, int(h * settings.gel_steep_frac)), plateau)
    if (x0, y0, x1, y1) == (0, 0, w, h):
        return None, "jel kenarı bulunamadı; bütün görüntü kullanıldı" + (f" ({nx}{'; ' if nx and ny else ''}{ny})" if nx or ny else "")
    mx, my = int(round(w * settings.gel_margin_frac)), int(round(h * settings.gel_margin_frac))
    box = (x0 + (mx if x0 else 0), y0 + (my if y0 else 0), x1 - (mx if x1 < w else 0), y1 - (my if y1 < h else 0))
    return box, f"jel bölgesi x {box[0]}–{box[2]}, y {box[1]}–{box[3]} px (dışı zemin değeriyle dolduruldu)"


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

    region, region_note = (None, "")
    if settings.gel_region == "auto":
        region, region_note = find_gel_region(img, settings)
    inside = img if region is None else img[region[1]:region[3], region[0]:region[2]]
    if settings.invert == "auto":
        inverted, reason = needs_invert(inside)
        if region is not None:
            reason += " (karar jel bölgesi içinden)"
    else:
        inverted = settings.invert == "on"
        reason = "elle: ters çevrildi" if inverted else "elle: çevrilmedi"
    if inverted:
        img = 1.0 - img
    clipped = img >= settings.saturation_level  # in band polarity: a clipped band is at the top of the range
    if region is not None:
        keep_sat = np.zeros(img.shape, bool)
        keep_sat[region[1]:region[3], region[0]:region[2]] = True
        clipped &= keep_sat
    area = img.size if region is None else (region[2] - region[0]) * (region[3] - region[1])
    saturated = float(clipped.sum()) / area if area else 0.0
    if region is not None:  # blank the surround with the slab background (after inversion)
        background = float(np.median(img[region[1]:region[3], region[0]:region[2]]))
        keep = np.zeros(img.shape, bool)
        keep[region[1]:region[3], region[0]:region[2]] = True
        img = np.where(keep, img, background).astype(np.float32)
    if settings.median_ksize:
        img = cv2.medianBlur(img, settings.median_ksize)
    if settings.clahe:
        clahe = cv2.createCLAHE(clipLimit=float(settings.clahe_clip),
                                tileGridSize=(int(settings.clahe_tile), int(settings.clahe_tile)))
        img = clahe.apply(np.clip(img * 65535.0, 0, 65535).astype(np.uint16)).astype(np.float32) / 65535.0
    return Processed(np.clip(img, 0.0, 1.0), inverted, reason, matrix, settings, region, region_note, saturated, clipped)
