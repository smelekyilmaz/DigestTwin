"""Bands from the DigestTwin U-Net (v2) mask.

The network itself lives in ``gel_model.py`` (project root, PyTorch); this module
does not import torch. It only turns a band mask (1 = band, 0 = background, same
size and coordinates as the processed image) into the ``DetectedBand`` list the
rest of Module 04 already uses, so lanes, calibration, Module 05 and the report
work unchanged.

Per lane, the central columns (``BandSettings.center_frac``) are read; a row is a
band row when at least ``min_row_cover_frac`` of those columns are mask. A run of
at least ``min_band_rows`` consecutive band rows is one band; its y is the
coverage-weighted centre of the run. The well zone (``ignore_top_frac``) and the
edge rule (``edge_margin_px``) are applied as for the classical detector. The
area is the baseline-corrected lane profile (same as the classical detector)
summed over the band's mask rows; the classical half-height width is not used
because the mask centre need not be a profile peak (width 0 there).

Limitation: two bands whose masks touch inside a lane become one band.
"""

from __future__ import annotations

import importlib.util
from collections.abc import Sequence
from pathlib import Path

import numpy as np

from digesttwin.image.bands import DetectedBand, edge_limits, lane_band_profile, normalise
from digesttwin.image.lanes import LaneBox
from digesttwin.image.settings import BandSettings, UnetSettings

ROOT = Path(__file__).resolve().parents[2]
METHOD_UNET = "unet"
METHOD_CLASSIC = "classic"
METHOD_LABELS = {METHOD_UNET: "DigestTwin U-Net (v2)", METHOD_CLASSIC: "Klasik (profil + tepe bulma)"}


def model_path(settings: UnetSettings) -> Path:
    return ROOT / settings.model_file


def unet_status(settings: UnetSettings) -> tuple[bool, str]:
    """(available, reason in Turkish). Checks torch and the weight file without importing torch."""
    if importlib.util.find_spec("torch") is None:
        return False, "PyTorch (torch) kurulu değil"
    if not model_path(settings).is_file():
        return False, f"model dosyası bulunamadı ({settings.model_file})"
    return True, ""


def _runs(rows: np.ndarray) -> list[tuple[int, int]]:
    """[start, end) of consecutive True values."""
    padded = np.concatenate([[False], rows, [False]]).astype(np.int8)
    change = np.flatnonzero(np.diff(padded))
    return list(zip(change[0::2].tolist(), change[1::2].tolist()))


def bands_from_mask(mask: np.ndarray, img: np.ndarray, lanes: Sequence[LaneBox], settings: BandSettings,
                    unet: UnetSettings, region: tuple[int, int, int, int] | None = None) -> list[DetectedBand]:
    """Bands per lane from a band mask aligned with ``img`` (the processed image)."""
    if mask.shape != img.shape:
        raise ValueError(f"Maske boyutu {mask.shape} görüntü boyutuyla {img.shape} aynı değil.")
    band = mask.astype(bool)
    top = int(img.shape[0] * settings.ignore_top_frac)
    lo, hi = edge_limits(img.shape[0], region, int(settings.edge_margin_px))
    bands: list[DetectedBand] = []
    for index, lane in enumerate(lanes):
        margin = lane.width * (1.0 - settings.center_frac) / 2.0
        a = max(0, int(round(lane.x0 + margin)))
        b = min(img.shape[1], max(a + 1, int(round(lane.x1 - margin))))
        cover = band[:, a:b].mean(axis=1)
        corrected = None
        for start, end in _runs(cover >= unet.min_row_cover_frac):
            if end - start < unet.min_band_rows:
                continue
            w = cover[start:end]
            y = float(np.sum(np.arange(start, end) * w) / np.sum(w))
            if y < top or y < lo or y > hi:
                continue
            if corrected is None:
                corrected, _ = lane_band_profile(img, lane, settings)
            bands.append(DetectedBand(index, y, 0.0, False, float(corrected[start:end].sum())))
    return normalise(bands)
