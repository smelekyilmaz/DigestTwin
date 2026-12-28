"""Lanes and bands from a band-segmentation mask: DigestTwin V16.1 (U-Net++) or U-Net (v2).

The networks live in ``gel_model_v16.py`` (V16.1) and ``gel_model.py`` (v2) in the
project root (PyTorch); this module imports torch only inside ``model_probability``.
Each model keeps its own input, scaling and threshold (V16.1: raw cropped/rotated
image, its own ``prepare_image``, prob >= 0.55; v2: ``network_input``, prob > 0.5). It only turns a band mask (1 = band, 0 = background, same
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

Lanes (``lanes_from_mask``, ``unet.lane_method`` "centres"): connected mask blobs
smaller than ``lane_min_area_px``, outside the gel region or where no band can be
(well zone, edge margin) are dropped. Blob centres are grouped: a blob joins a lane
when its centre is within ``lane_same_frac`` x the typical (median) blob width of the
lane's centre. Typical width = area-weighted median blob width. Blobs wider than
``lane_wide_factor`` x typical width (touching bands of neighbouring lanes) are cut
into k = round(width / typical) pieces of equal width. Overlapping neighbour boxes are cut halfway between the
two lane centres, so one box never covers two lanes. Lanes narrower than
``min_width_frac`` of the image are dropped; an expected lane count keeps the
strongest lanes (mask area). "column_union" is the old rule (x ranges joined column
by column), kept to reproduce Deney 6.

Limitations: two bands whose masks touch inside a lane become one band; a lane
with no masked band is not found; with strongly curved ("smiling") rows a lane's
centres may drift more than half a band width. Lanes can be corrected by hand in
Module 04.
"""

from __future__ import annotations

import importlib.util
from collections.abc import Sequence
from pathlib import Path

import numpy as np
import cv2
from scipy import ndimage as ndi

from digesttwin.image.bands import DetectedBand, edge_limits, lane_band_profile, normalise
from dataclasses import replace

from digesttwin.image.lanes import LaneBox, LaneResult
from digesttwin.image.preprocess import _crop_box, preprocess
from digesttwin.image.settings import BandSettings, LaneSettings, PreprocessSettings, UnetSettings
from digesttwin.image.unet_post import PostSettings, split_run

ROOT = Path(__file__).resolve().parents[2]
METHOD_V16 = "unetpp_v16"
METHOD_UNET = "unet"
METHOD_CLASSIC = "classic"
METHOD_LABELS = {METHOD_V16: "DigestTwin V16.1 (U-Net++)", METHOD_UNET: "DigestTwin U-Net (v2)",
                 METHOD_CLASSIC: "Klasik (profil + tepe bulma)"}
MODEL_METHODS = (METHOD_V16, METHOD_UNET)  # methods that use a network mask
FALLBACK = {METHOD_V16: METHOD_UNET, METHOD_UNET: METHOD_CLASSIC}  # used when a model cannot run


def is_model(method: str) -> bool:
    return method in MODEL_METHODS


def model_file(settings: UnetSettings, method: str = METHOD_UNET) -> str:
    return settings.v16_model_file if method == METHOD_V16 else settings.model_file


def model_path(settings: UnetSettings, method: str = METHOD_UNET) -> Path:
    return ROOT / model_file(settings, method)


def unet_status(settings: UnetSettings, method: str = METHOD_UNET) -> tuple[bool, str]:
    """(available, reason in Turkish). Checks torch and the weight file without importing torch."""
    if method == METHOD_CLASSIC:
        return True, ""
    if importlib.util.find_spec("torch") is None:
        return False, "PyTorch (torch) kurulu değil"
    if not model_path(settings, method).is_file():
        return False, f"model dosyası bulunamadı ({model_file(settings, method)})"
    return True, ""


def resolve_method(settings: UnetSettings, wanted: str) -> tuple[str, list[str]]:
    """(method that can run, Turkish notes): V16.1 -> v2 -> classic when a model is missing."""
    method, notes = wanted, []
    while method != METHOD_CLASSIC:
        ok, reason = unet_status(settings, method)
        if ok:
            break
        nxt = FALLBACK[method]
        notes.append(f"{METHOD_LABELS[method]} çalıştırılamıyor: {reason}. {METHOD_LABELS[nxt]} kullanılıyor.")
        method = nxt
    return method, notes


def model_gray(raw: np.ndarray) -> np.ndarray:
    """Grey float32 copy with the file's own values (colour -> channel mean, as V16.1's prepare_image)."""
    a = np.asarray(raw).astype(np.float32)
    return a[..., :3].mean(-1) if a.ndim == 3 else a


def geometry(img: np.ndarray, settings: PreprocessSettings) -> np.ndarray:
    """Only the crop and rotation of ``preprocess`` (same box, matrix and interpolation): same coordinates."""
    x0, y0, x1, y1 = _crop_box(img.shape[:2], settings.crop)
    out = img[y0:y1, x0:x1].astype(np.float32, copy=True)
    if settings.rotate_deg:
        h, w = out.shape[:2]
        m = cv2.getRotationMatrix2D((w / 2.0, h / 2.0), float(settings.rotate_deg), 1.0)
        out = cv2.warpAffine(out, m, (w, h), flags=cv2.INTER_LINEAR, borderMode=cv2.BORDER_REPLICATE)
    return out


def network_input(gray: np.ndarray, settings: PreprocessSettings, unet: UnetSettings, method: str = METHOD_UNET,
                  raw: np.ndarray | None = None) -> tuple[np.ndarray, str]:
    """Image given to the network, in processed-image coordinates, and a note (Turkish) for the screen.

    V16.1 needs ``raw`` (LoadedImage.raw): it gets the cropped/rotated file values and scales them itself.
    """
    if method == METHOD_V16:
        if raw is None:
            raise ValueError("V16.1 için ham görüntü (raw) gerekli")
        image = geometry(model_gray(raw), settings)
        if settings.invert != "on":  # "auto" and "off": the file values, unchanged
            return (image,
                    "kırpılmış/döndürülmüş ham görüntü (dosyadaki değerler; ters çevirme, jel bölgesi doldurma, medyan, "
                    "CLAHE ve 0–1 ölçekleme yok; ölçeklemeyi model kendisi yapar)")
        # Only when the user chose "Ters çevir" (dark bands on a light background): flip within the file's own value
        # range, so the network sees light bands. The automatic decision is not used here: on GelGenie images it
        # took 4 of 72 light-band gels for dark ones (see docs/PROGRESS.md).
        return (float(image.max()) + float(image.min()) - image,
                "kırpılmış/döndürülmüş ham görüntü, elle seçilen 'Ters çevir' ile dosyanın değer aralığında ters "
                "çevrildi (bantlar açık renkli; jel bölgesi doldurma, medyan, CLAHE ve 0–1 ölçekleme yok; ölçeklemeyi "
                "model kendisi yapar)")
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


_NETS: dict[tuple[str, int], object] = {}


def model_probability(method: str, image: np.ndarray, unet: UnetSettings) -> np.ndarray:
    """Band probability (0–1), same size as ``image`` (from ``network_input``). Imports torch."""
    image = np.ascontiguousarray(image, dtype=np.float32)
    if method == METHOD_V16:
        import gel_model_v16  # torch is imported only here

        path = model_path(unet, method)
        key = (str(path), path.stat().st_mtime_ns)
        if key not in _NETS:
            _NETS.clear()
            _NETS[key] = gel_model_v16.load_model(path)  # checks the SHA-256
        return np.asarray(gel_model_v16.predict_probability(_NETS[key], image, tta=bool(unet.tta)), np.float32)
    if method == METHOD_UNET:
        import gel_model  # torch is imported only here

        return np.asarray(gel_model.predict_probability(image, tta=bool(unet.tta)), np.float32)
    raise ValueError(f"Model yöntemi değil: {method!r}")


def model_threshold(method: str) -> float:
    if method == METHOD_V16:
        import gel_model_v16

        return float(gel_model_v16.ESIK)
    import gel_model

    return float(gel_model.ESIK)


def model_mask(method: str, prob: np.ndarray) -> np.ndarray:
    """Boolean mask with each model's own threshold rule (V16.1: >= 0.55, v2: > 0.5)."""
    t = model_threshold(method)
    return prob >= t if method == METHOD_V16 else prob > t


def _runs(rows: np.ndarray) -> list[tuple[int, int]]:
    """[start, end) of consecutive True values."""
    padded = np.concatenate([[False], rows, [False]]).astype(np.int8)
    change = np.flatnonzero(np.diff(padded))
    return list(zip(change[0::2].tolist(), change[1::2].tolist()))


def _lane_blobs(band: np.ndarray, unet: UnetSettings, region: tuple[int, int, int, int] | None,
                bands: BandSettings | None) -> tuple[list[tuple[int, int, float, float, np.ndarray]], np.ndarray]:
    """Blobs that may define lanes, as (x0, x1, centre x, area, mask pixels per column), and their pixel mask.

    Small blobs (< lane_min_area_px) are dropped. With ``region`` only blobs whose centre is inside the gel region
    count; with ``bands`` only blobs whose centre row could be a band (below the well zone, inside the edge margin).
    """
    labels, n = ndi.label(band)
    if not n:
        return [], np.zeros(band.shape, bool)
    index = range(1, n + 1)
    areas = np.asarray(ndi.sum(band, labels, index))
    centres = ndi.center_of_mass(band, labels, index)
    h = band.shape[0]
    top, lo, hi = 0.0, 0.0, float(h)
    if bands is not None:
        top = h * bands.ignore_top_frac
        lo, hi = edge_limits(h, region, int(bands.edge_margin_px))
    blobs, keep = [], []
    for k, (sl, area, (cy, cx)) in enumerate(zip(ndi.find_objects(labels), areas, centres), start=1):
        if area < unet.lane_min_area_px or cy < top or cy < lo or cy > hi:
            continue
        if region is not None and not region[0] <= cx < region[2]:
            continue
        columns = (labels[sl] == k).sum(axis=0).astype(np.float64)
        blobs.append((sl[1].start, sl[1].stop, float(cx), float(area), columns))
        keep.append(k)
    return blobs, np.isin(labels, keep)


def _column_union(profile: np.ndarray, settings: LaneSettings) -> list[tuple[int, int, float]]:
    """Old rule: runs of covered columns, closer runs merged (can join neighbouring lanes)."""
    merged: list[list[int]] = []
    for a, b in _runs(profile > 0):
        if merged and a - merged[-1][1] <= settings.merge_gap_px:
            merged[-1][1] = b
        else:
            merged.append([a, b])
    return [(a, b, float(profile[a:b].sum())) for a, b in merged]


def _weighted_median(values: list[float], weights: list[float]) -> float:
    order = np.argsort(values)
    v, w = np.asarray(values, float)[order], np.asarray(weights, float)[order]
    return float(v[np.searchsorted(np.cumsum(w), w.sum() / 2.0)])


def _split_wide(blob: tuple, typical: float) -> list[tuple[int, int, float, float]]:
    """A blob about k typical widths wide (k = round(width / typical) >= 2) is k touching lanes' bands: it is cut
    into k pieces of equal width; each piece's centre and area come from the blob's mask pixels per column."""
    x0, x1, _, _, columns = blob
    k = max(2, int(round((x1 - x0) / typical)))
    edges = np.linspace(0, len(columns), k + 1).round().astype(int)
    pieces = []
    for a, b in zip(edges[:-1], edges[1:]):
        c = columns[a:b]
        if b > a and c.sum() > 0:
            pieces.append((x0 + int(a), x0 + int(b), float(x0 + np.sum(np.arange(a, b) * c) / c.sum()), float(c.sum())))
    return pieces


def _centre_groups(blobs: list[tuple], unet: UnetSettings) -> list[tuple[int, int, float]]:
    """Lanes as groups of blob centres; a box never covers two lanes (overlaps cut between the lane centres).

    Typical band width = area-weighted median blob width (small fragments hardly count). Wider blobs (spanning
    lanes) are cut into pieces of about one typical width (``_split_wide``).
    """
    typical = _weighted_median([b[1] - b[0] for b in blobs], [b[3] for b in blobs])
    core: list[tuple[int, int, float, float]] = []
    for b in blobs:
        core += [b[:4]] if b[1] - b[0] <= unet.lane_wide_factor * typical else _split_wide(b, typical)
    groups: list[list[tuple[int, int, float, float]]] = []
    for blob in sorted(core, key=lambda b: b[2]):
        if groups:
            g = groups[-1]
            centre = sum(b[2] * b[3] for b in g) / sum(b[3] for b in g)
            if blob[2] - centre <= unet.lane_same_frac * typical:
                g.append(blob)
                continue
        groups.append([blob])
    lanes = []
    for g in groups:
        area = sum(b[3] for b in g)
        lanes.append([min(b[0] for b in g), max(b[1] for b in g), sum(b[2] * b[3] for b in g) / area, area])
    for left, right in zip(lanes, lanes[1:]):
        if left[1] > right[0]:  # overlapping boxes: cut halfway between the two lane centres
            cut = int(round((left[2] + right[2]) / 2))
            left[1], right[0] = min(left[1], cut), max(right[0], cut)
    return [(int(a), int(b), float(area)) for a, b, _, area in lanes]


def lanes_from_mask(mask: np.ndarray, settings: LaneSettings, unet: UnetSettings,
                    region: tuple[int, int, int, int] | None = None, bands: BandSettings | None = None) -> LaneResult:
    """Lanes from the band blobs of the mask (``unet.lane_method``). ``profile``: counted mask pixels per column.

    ``region`` (gel region) and ``bands`` (well zone, edge margin) limit the blobs that may define lanes, as for
    the bands themselves; without them every blob counts.
    """
    band = mask.astype(bool)
    blobs, kept = _lane_blobs(band, unet, region, bands)
    profile = kept.sum(axis=0).astype(np.float64)
    if unet.lane_method == "column_union":
        candidates = _column_union(profile, settings)
    else:
        candidates = _centre_groups(blobs, unet) if blobs else []
    min_width = max(3, int(band.shape[1] * settings.min_width_frac))
    regions = [(a, b, s) for a, b, s in candidates if b - a >= min_width]
    warnings: list[str] = []
    if settings.expected:
        if len(regions) > settings.expected:
            strongest = sorted(regions, key=lambda r: r[2], reverse=True)[: settings.expected]
            regions = sorted(strongest)
            warnings.append(f"{len(candidates)} aday bölgeden en güçlü {settings.expected} tanesi şerit seçildi.")
        elif len(regions) < settings.expected:
            warnings.append(f"Beklenen {settings.expected} şerit, bulunan {len(regions)}. Şerit tablosundan elle düzeltin.")
    if not regions:
        warnings.append("U-Net maskesinde şerit bulunamadı (maskede bant yok).")
    lanes = tuple(LaneBox(int(a), int(b), f"Şerit {i}") for i, (a, b, _) in enumerate(regions, start=1))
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


def region_dropped_components(mask: np.ndarray, region: tuple[int, int, int, int] | None, bands: BandSettings,
                              unet: UnetSettings) -> int:
    """Number of model mask components dropped only because of the gel region (information for the screen).

    A component counts if it is at least ``unet.lane_min_area_px`` large, lies below the well zone, would pass the
    image-edge limit without a region, and fails the region's limits (outside its columns, or nearer than
    ``bands.edge_margin_px`` to its top / bottom edge). Detection is not changed by this count.
    """
    if region is None or mask is None:
        return 0
    band = mask.astype(bool)
    labels, n = ndi.label(band)
    if not n:
        return 0
    h = band.shape[0]
    index = range(1, n + 1)
    areas = np.asarray(ndi.sum(band, labels, index))
    centres = ndi.center_of_mass(band, labels, index)
    margin = int(bands.edge_margin_px)
    lo_n, hi_n = edge_limits(h, None, margin)
    lo_r, hi_r = edge_limits(h, region, margin)
    top = h * bands.ignore_top_frac
    dropped = 0
    for area, (cy, cx) in zip(areas, centres):
        if area < unet.lane_min_area_px or cy < top or not lo_n <= cy <= hi_n:
            continue
        if not (lo_r <= cy <= hi_r and region[0] <= cx < region[2]):
            dropped += 1
    return dropped
