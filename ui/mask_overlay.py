"""Drawing only: tint the model's band mask on the marked gel image (no model run, no measurement)."""

from __future__ import annotations

import cv2
import numpy as np

MASK_COLOR = (200, 30, 30)  # semi-transparent red, as in the lane-check images
MASK_ALPHA = 0.55


def tint_mask(marked: np.ndarray, processed: np.ndarray, mask: np.ndarray,
              color: tuple[int, int, int] = MASK_COLOR, alpha: float = MASK_ALPHA) -> np.ndarray:
    """Return a copy of ``marked`` (RGB uint8 from ``overlay``) with mask pixels blended towards ``color``.

    Lane boxes and band ticks stay on top: pixels where ``marked`` differs from the plain processed image are
    annotations and are not tinted. A mask of another size is resized (nearest neighbour) to the image.
    """
    h, w = marked.shape[:2]
    m = mask.astype(bool)
    if m.shape != (h, w):
        m = cv2.resize(m.astype(np.uint8), (w, h), interpolation=cv2.INTER_NEAREST).astype(bool)
    plain = np.clip(processed * 255.0, 0, 255).astype(np.uint8)
    annotated = np.any(marked != plain[:, :, None], axis=2)
    sel = m & ~annotated
    out = marked.copy()
    blended = (1.0 - alpha) * out[sel].astype(np.float32) + alpha * np.asarray(color, np.float32)
    out[sel] = np.clip(blended, 0, 255).astype(np.uint8)
    return out
