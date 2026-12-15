"""Lanes and bands from the DigestTwin U-Net (v2) mask.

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

Lanes (``lanes_from_mask``): connected mask blobs smaller than
``lane_min_area_px`` are dropped; the x ranges of the remaining blobs are joined
column by column, and each run of covered columns is one lane. Runs closer than
``LaneSettings.merge_gap_px`` are merged and runs narrower than
``min_width_frac`` of the image are dropped, as in the classical detector; an
expected lane count keeps the strongest runs (mask area).

Limitations: two bands whose masks touch inside a lane become one band; a lane
with no masked band is not found; smiling or smeared bands can join
neighbouring lanes. Lanes can be corrected by hand in Module 04.
"""

from __future__ import annotations

import importlib.util
from collections.abc import Sequence
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

from digesttwin.image.bands import DetectedBand, edge_limits, lane_band_profile, normalise
from dataclasses import replace

from digesttwin.image.lanes import LaneBox, LaneResult
from digesttwin.image.preprocess import preprocess
from digesttwin.image.settings import BandSettings, LaneSettings, PreprocessSettings, UnetSettings
from digesttwin.image.unet_post import PostSettings, split_run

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


def network_input(gray: np.ndarray, settings: PreprocessSettings, unet: UnetSettings) -> tuple[np.ndarray, str]:
    """Image given to the network, in processed-image coordinates, and a note (Turkish) for the screen."""
    if unet.input == "raw" and settings.crop is None and not settings.rotate_deg:
        return gray, "ham gri görüntü"
    if unet.input == "processed_no_median":
        img = preprocess(gray, replace(settings, median_ksize=0, clahe=False)).image
        return img, "kırpılmış/döndürülmüş, gerekirse ters çevrilmiş görüntü (medyan filtre ve CLAHE yok)"
    img = preprocess(gray, replace(settings, invert="off", median_ksize=0, clahe=False)).image
    note = "kırpılmış/döndürülmüş görüntü; ters çevrilmedi, medyan filtre ve CLAHE yok (eğitimdeki gibi)"
    if unet.input == "raw":
        note += "; ham girdi kırpma/döndürme varken koordinat uyuşmadığı için kullanılmadı"
    return img, note


def _runs(rows: np.ndarray) -> list[tuple[int, int]]:
    """[start, end) of consecutive True values."""
    padded = np.concatenate([[False], rows, [False]]).astype(np.int8)
    change = np.flatnonzero(np.diff(padded))
    return list(zip(change[0::2].tolist(), change[1::2].tolist()))


def lanes_from_mask(mask: np.ndarray, settings: LaneSettings, unet: UnetSettings) -> LaneResult:
    """Lanes from the x ranges of the mask's band blobs (column union). ``profile``: kept mask pixels per column."""
    band = mask.astype(bool)
    labels, n = ndi.label(band)
    areas = np.asarray(ndi.sum(band, labels, range(1, n + 1))) if n else np.zeros(0)
    kept = np.isin(labels, np.flatnonzero(areas >= unet.lane_min_area_px) + 1)
    profile = kept.sum(axis=0).astype(np.float64)
    merged: list[list[int]] = []
    for a, b in _runs(profile > 0):
        if merged and a - merged[-1][1] <= settings.merge_gap_px:
            merged[-1][1] = b
        else:
            merged.append([a, b])
    min_width = max(3, int(band.shape[1] * settings.min_width_frac))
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
        warnings.append("U-Net maskesinde şerit bulunamadı (maskede bant yok).")
    lanes = tuple(LaneBox(int(a), int(b), f"Şerit {i}") for i, (a, b) in enumerate(regions, start=1))
    return LaneResult(lanes, profile, 0.0, tuple(warnings))


def bands_from_mask(mask: np.ndarray, img: np.ndarray, lanes: Sequence[LaneBox], settings: BandSettings,
                    unet: UnetSettings, region: tuple[int, int, int, int] | None = None,
                    prob: np.ndarray | None = None, post: PostSettings | None = None) -> list[DetectedBand]:
    """Bands per lane from a band mask aligned with ``img`` (the processed image).

    ``prob`` + ``post`` (optional, ``unet_post``): with ``post.split`` a run of band rows is split at valleys of
    the probability profile. Without them the result is exactly the unprocessed one. Small components are removed
    by the caller (``unet_post.clean_mask``) so that lanes and bands see the same mask.
    """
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
        splitting = post is not None and post.split and prob is not None
        for run_start, run_end in _runs(cover >= unet.min_row_cover_frac):
            if run_end - run_start < unet.min_band_rows:
                continue
            pieces = [(run_start, run_end)]
            if splitting:
                profile = prob[run_start:run_end, a:b].mean(axis=1)
                pieces = [(run_start + s0, run_start + s1) for s0, s1 in split_run(profile, post)]
            for start, end in pieces:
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
