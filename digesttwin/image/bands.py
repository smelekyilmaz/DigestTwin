"""Band detection inside each lane.

For each lane, the horizontal profile (row means of the central part of the
lane) is baseline-corrected (rolling minimum, smoothed), filtered with
Savitzky–Golay and searched with scipy ``find_peaks`` (prominence, distance).
The band position is the sub-pixel peak (parabolic fit); the intensity is the
baseline-corrected area at half height, relative to the strongest band in the
image (not a DNA amount). Manually added bands carry ``manual=True``.

Edge rule: a peak closer than ``edge_margin_px`` to the top or bottom edge of the
gel region (``Processed.gel_region``; the whole image when no region was found)
is not a band. The edge of the slab or of the picture makes a step in the lane
profile that ``find_peaks`` would otherwise report (e.g. y = 1018.5 in a
1024 px image). ``edge_margin_px = 0`` keeps every peak.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, replace

import numpy as np
from scipy.ndimage import minimum_filter1d, uniform_filter1d
from scipy.signal import find_peaks, peak_widths, savgol_filter

from digesttwin.image.lanes import LaneBox
from digesttwin.image.settings import BandSettings


@dataclass(frozen=True)
class DetectedBand:
    lane: int  # index into the lane list (0-based)
    y: float  # processed-image row (px), sub-pixel
    intensity: float  # relative (strongest band in the image = 1)
    manual: bool = False
    area: float = 0.0  # raw baseline-corrected area (arbitrary units)


def lane_band_profile(img: np.ndarray, lane: LaneBox, settings: BandSettings) -> tuple[np.ndarray, np.ndarray]:
    """(raw corrected profile, smoothed profile) along y for one lane."""
    margin = lane.width * (1.0 - settings.center_frac) / 2.0
    a = int(round(lane.x0 + margin))
    b = max(a + 1, int(round(lane.x1 - margin)))
    a, b = max(0, a), min(img.shape[1], b)
    profile = img[:, a:b].mean(axis=1).astype(np.float64)
    window = max(3, int(settings.bg_window_px) | 1)
    baseline = uniform_filter1d(minimum_filter1d(profile, window, mode="nearest"), window, mode="nearest")
    corrected = profile - np.minimum(baseline, profile)
    sg = max(settings.savgol_poly + 2, int(settings.savgol_window) | 1)
    smooth = savgol_filter(corrected, sg, settings.savgol_poly, mode="nearest") if len(corrected) > sg else corrected
    return corrected, smooth


def dynamic_range(img: np.ndarray) -> float:
    p50, p995 = np.percentile(img, [50, 99.5])
    return float(p995 - p50)


def _subpixel(smooth: np.ndarray, i: int) -> float:
    if 0 < i < len(smooth) - 1:
        a, b, c = smooth[i - 1], smooth[i], smooth[i + 1]
        denom = a - 2 * b + c
        if denom < 0:
            return i + 0.5 * (a - c) / denom
    return float(i)


def _area(corrected: np.ndarray, smooth: np.ndarray, y: float) -> float:
    i = int(round(min(max(y, 0), len(smooth) - 1)))
    _, _, left, right = peak_widths(smooth, [i], rel_height=0.5)
    lo, hi = int(np.floor(left[0])), int(np.ceil(right[0])) + 1
    return float(corrected[max(0, lo):min(len(corrected), hi)].sum())


def edge_limits(height: int, region: tuple[int, int, int, int] | None, margin_px: int) -> tuple[float, float]:
    """(lowest, highest) allowed peak row: ``margin_px`` inside the gel region's top / bottom edge."""
    y0, y1 = (0, height) if region is None else (int(region[1]), int(region[3]))
    return y0 + margin_px, y1 - 1 - margin_px


def detect_bands(img: np.ndarray, lanes: Sequence[LaneBox], settings: BandSettings,
                 region: tuple[int, int, int, int] | None = None) -> list[DetectedBand]:
    """Bands per lane. ``region``: gel region (x0, y0, x1, y1) in processed px, for the edge rule."""
    prominence = max(settings.abs_floor, settings.prominence_frac * dynamic_range(img))
    top = int(img.shape[0] * settings.ignore_top_frac)
    lo, hi = edge_limits(img.shape[0], region, int(settings.edge_margin_px))
    bands: list[DetectedBand] = []
    for index, lane in enumerate(lanes):
        corrected, smooth = lane_band_profile(img, lane, settings)
        peaks, _ = find_peaks(smooth, prominence=prominence, distance=max(1, int(settings.min_distance_px)))
        for p in peaks:
            if p < top or p < lo or p > hi:
                continue
            y = _subpixel(smooth, int(p))
            bands.append(DetectedBand(index, y, 0.0, False, _area(corrected, smooth, y)))
    return normalise(bands)


def measure_band(img: np.ndarray, lane: LaneBox, lane_index: int, y: float, settings: BandSettings) -> DetectedBand:
    """Band added by hand: measure its area at ``y`` (intensity set by ``normalise``)."""
    corrected, smooth = lane_band_profile(img, lane, settings)
    return DetectedBand(lane_index, float(y), 0.0, True, _area(corrected, smooth, y))


def normalise(bands: Sequence[DetectedBand]) -> list[DetectedBand]:
    top = max((b.area for b in bands), default=0.0)
    ordered = sorted(bands, key=lambda b: (b.lane, b.y))
    return [replace(b, intensity=(b.area / top if top > 0 else 0.0)) for b in ordered]
