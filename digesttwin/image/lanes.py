"""Lane detection from the vertical intensity projection.

Column means of the processed image (bright bands) give one value per x.
A rolling-minimum baseline removes background tilt; regions above a threshold
(the larger of a fraction of the strongest lane signal and k × background
noise) are lanes. With an expected lane count, the strongest regions are kept.
A manually corrected lane list can replace the automatic one.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy.ndimage import minimum_filter1d, uniform_filter1d

from digesttwin.image.settings import LaneSettings


@dataclass(frozen=True)
class LaneBox:
    x0: int  # inclusive
    x1: int  # exclusive
    name: str
    is_ladder: bool = False
    manual: bool = False

    @property
    def center(self) -> float:
        return (self.x0 + self.x1) / 2.0

    @property
    def width(self) -> int:
        return self.x1 - self.x0


@dataclass(frozen=True)
class LaneResult:
    lanes: tuple[LaneBox, ...]
    profile: np.ndarray  # baseline-corrected projection
    threshold: float
    warnings: tuple[str, ...] = field(default_factory=tuple)


def lane_profile(img: np.ndarray, settings: LaneSettings) -> np.ndarray:
    w = img.shape[1]
    projection = img.mean(axis=0).astype(np.float64)
    window = max(15, int(w * settings.baseline_window_frac) | 1)
    baseline = uniform_filter1d(minimum_filter1d(projection, window, mode="nearest"), window, mode="nearest")
    corrected = projection - np.minimum(baseline, projection)
    return uniform_filter1d(corrected, 5, mode="nearest")


def _runs(mask: np.ndarray) -> list[tuple[int, int]]:
    edges = np.diff(np.concatenate([[0], mask.astype(np.int8), [0]]))
    return list(zip(np.flatnonzero(edges == 1), np.flatnonzero(edges == -1)))


def detect_lanes(img: np.ndarray, settings: LaneSettings) -> LaneResult:
    profile = lane_profile(img, settings)
    w = img.shape[1]
    low = np.sort(profile)[: max(1, len(profile) // 2)]
    noise = 1.4826 * float(np.median(np.abs(low - np.median(low))))
    threshold = max(settings.abs_floor, settings.threshold_frac * float(profile.max()), float(np.median(low)) + settings.noise_k * noise)
    runs = _runs(profile > threshold)
    merged: list[list[int]] = []
    for a, b in runs:
        if merged and a - merged[-1][1] <= settings.merge_gap_px:
            merged[-1][1] = b
        else:
            merged.append([a, b])
    min_width = max(3, int(w * settings.min_width_frac))
    regions = [(a, b) for a, b in merged if b - a >= min_width]
    warnings: list[str] = []
    if settings.expected:
        if len(regions) > settings.expected:
            strength = sorted(regions, key=lambda r: float(profile[r[0]:r[1]].sum()), reverse=True)
            regions = sorted(strength[: settings.expected])
            warnings.append(f"{len(merged)} aday bölgeden en güçlü {settings.expected} tanesi şerit seçildi.")
        elif len(regions) < settings.expected:
            warnings.append(f"Beklenen {settings.expected} şerit, bulunan {len(regions)}. Şerit tablosundan elle düzeltin.")
    if not regions:
        warnings.append("Şerit bulunamadı (görüntü boş veya kontrast çok düşük).")
    lanes = tuple(LaneBox(int(a), int(b), f"Şerit {i}") for i, (a, b) in enumerate(regions, start=1))
    return LaneResult(lanes, profile, threshold, tuple(warnings))
