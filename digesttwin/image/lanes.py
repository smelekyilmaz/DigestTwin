"""Lane detection from the vertical intensity projection.

Column means of the processed image (bright bands) give one value per x.
A rolling-minimum baseline removes background tilt; regions above a threshold
(the larger of a fraction of the strongest lane signal and k × background
noise) are lanes. Optionally the column statistic is a high percentile instead
of the mean (a lane with one faint band is otherwise averaged away), and a
region holding several peaks at least ``split_spacing_frac`` × width apart is
split at the valleys between them (tightly packed lanes). With an expected
lane count, the strongest regions are kept.
A manually corrected lane list can replace the automatic one.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy.ndimage import minimum_filter1d, uniform_filter1d
from scipy.signal import find_peaks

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
    window = max(15, int(w * settings.baseline_window_frac) | 1)

    def corrected(projection: np.ndarray) -> np.ndarray:
        baseline = uniform_filter1d(minimum_filter1d(projection, window, mode="nearest"), window, mode="nearest")
        return uniform_filter1d(projection - np.minimum(baseline, projection), 5, mode="nearest")

    mean = corrected(img.mean(axis=0).astype(np.float64))
    if settings.projection == "mean":
        return mean
    pct = corrected(np.percentile(img, settings.projection_pct, axis=0).astype(np.float64))
    if settings.projection == "percentile":
        return pct
    # "combined": each profile scaled to its own maximum, then the larger value per column
    # (many-band lanes are strong in the mean, few-band lanes in the percentile)
    return np.maximum(mean / (mean.max() or 1.0), pct / (pct.max() or 1.0)) * float(mean.max())


def _runs(mask: np.ndarray) -> list[tuple[int, int]]:
    edges = np.diff(np.concatenate([[0], mask.astype(np.int8), [0]]))
    return list(zip(np.flatnonzero(edges == 1), np.flatnonzero(edges == -1)))


def _split(profile: np.ndarray, regions: list[list[int]], spacing: int, depth_frac: float) -> list[list[int]]:
    """Split a region between two peaks (at least ``spacing`` apart) when the valley between them is at least
    ``depth_frac`` below the lower of the two peaks (a shallow dip inside one lane is not split)."""
    out: list[list[int]] = []
    for a, b in regions:
        seg = profile[a:b]
        if b - a <= 2 or float(seg.max()) <= 0:
            out.append([a, b])
            continue
        peaks, _ = find_peaks(seg, distance=spacing, prominence=0.05 * float(seg.max()))
        cuts: list[int] = []
        for p0, p1 in zip(peaks, peaks[1:]):
            valley = p0 + int(np.argmin(seg[p0:p1]))
            if seg[valley] <= (1.0 - depth_frac) * min(float(seg[p0]), float(seg[p1])):
                cuts.append(a + valley)
        bounds = [a, *cuts, b]
        out += [[lo, hi] for lo, hi in zip(bounds, bounds[1:])]
    return out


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
    if settings.split_spacing_frac > 0:
        spacing = max(2, int(w * settings.split_spacing_frac), int(settings.split_min_spacing_px))
        merged = _split(profile, merged, spacing, settings.split_prominence_frac)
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
