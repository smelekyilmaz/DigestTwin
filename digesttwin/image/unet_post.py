"""Post-processing of a U-Net band mask (model independent).

Works on any network that gives a per-pixel band probability (0–1) and a threshold;
the network itself is not used here (no torch import).

1. ``clean_mask``: connected mask components smaller than ``min_area_px`` pixels are
   removed (dust / noise). Lanes and bands are then read from the cleaned mask.
2. ``split_run``: inside one run of band rows of a lane (see ``unet_bands``), the
   vertical profile of the probability map over the lane's centre columns is searched
   for peaks (scipy ``find_peaks``: prominence ``split_prominence`` in probability
   units, distance ``split_min_distance_px``). With two or more peaks the run is cut at
   the lowest point between neighbouring peaks, so touching bands become separate bands.

All values are model preferences chosen on the GelGenie validation images
(experiments/unet_son_isleme_secimi.py), not validated constants.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass
from typing import Any

import numpy as np
from scipy import ndimage as ndi
from scipy.signal import find_peaks


@dataclass(frozen=True)
class PostSettings:
    min_area_px: int = 0  # 0 = no component removal
    split: bool = False  # split touching bands at probability-profile valleys
    split_prominence: float = 0.1  # peak prominence in the probability profile (0–1)
    split_min_distance_px: int = 5  # minimum distance between two peaks (rows)

    @property
    def is_off(self) -> bool:
        return self.min_area_px <= 0 and not self.split

    def as_dict(self) -> dict[str, Any]:
        return asdict(self)

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> "PostSettings":
        return cls(int(data.get("min_area_px", 0)), bool(data.get("split", False)),
                   float(data.get("split_prominence", 0.1)), int(data.get("split_min_distance_px", 5)))

    def label(self) -> str:
        """Short Turkish description for tables."""
        if self.is_off:
            return "son işleme yok"
        parts = [f"leke < {self.min_area_px} px silinir"] if self.min_area_px > 0 else []
        if self.split:
            parts.append(f"bölme (belirginlik {self.split_prominence:g}, aralık {self.split_min_distance_px} px)")
        return "; ".join(parts)


OFF = PostSettings()


def clean_mask(mask: np.ndarray, post: PostSettings) -> np.ndarray:
    """Boolean mask without components smaller than ``post.min_area_px`` (8-connected)."""
    band = mask.astype(bool)
    if post.min_area_px <= 0 or not band.any():
        return band
    labels, n = ndi.label(band, structure=np.ones((3, 3), bool))
    areas = np.bincount(labels.ravel(), minlength=n + 1)
    keep = areas >= post.min_area_px
    keep[0] = False
    return keep[labels]


def split_run(profile: np.ndarray, post: PostSettings) -> list[tuple[int, int]]:
    """Sub-runs [start, end) of one run (relative indices) split at valleys between probability peaks."""
    n = len(profile)
    if not post.split or n < 3:
        return [(0, n)]
    peaks, _ = find_peaks(profile, prominence=post.split_prominence, distance=max(1, post.split_min_distance_px))
    if len(peaks) < 2:
        return [(0, n)]
    cuts = [int(a + np.argmin(profile[a:b + 1])) for a, b in zip(peaks[:-1], peaks[1:])]
    edges = [0, *cuts, n]
    return [(edges[i], edges[i + 1]) for i in range(len(edges) - 1) if edges[i + 1] > edges[i]]
