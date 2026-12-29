"""One real-gel analysis: lanes, bands, ladder calibration and (optional) label evaluation.

Lane and band lists come in already decided (automatic or manually corrected
in the UI), so this module only combines them. Used by Module 04 and read by
Module 05.
"""

from __future__ import annotations

import re
from collections.abc import Sequence
from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from digesttwin.exceptions import CalibrationError
from digesttwin.gel.ladders import Ladder
from digesttwin.image.bands import DetectedBand
from digesttwin.image.calibration import (
    STATUS_LADDER,
    STATUS_NONE,
    Calibration,
    auto_pairs,
    METHOD_LINEAR,
    METHOD_LABELS,
    fit_method,
    validate_pairs,
)
from digesttwin.image.evaluate import EvalResult, evaluate, transform_label
from digesttwin.image.labels import GelLabel
from digesttwin.image.lanes import LaneBox
from digesttwin.image.preprocess import Processed

DATA_UNLABELLED = "etiketsiz (kullanıcı görüntüsü)"
TABLE_COLUMNS = ["Şerit", "Merdiven şeridi", "Bant no", "y (px)", "Göreli yoğunluk", "Tahmini bp",
                 "Kalibrasyon durumu", "Manuel", "Merdiven", "Doygun"]
SATURATION_ROWS = 2  # rows above/below the band centre checked for clipped pixels


def band_saturated(processed: Processed, lane: LaneBox, band: DetectedBand, center_frac: float = 0.6) -> bool:
    """True if enough of the band's centre window (rows y±2 × the lane's central part) is clipped."""
    mask = processed.saturation_mask
    if mask is None:
        return False
    margin = lane.width * (1.0 - center_frac) / 2.0
    a, b = max(0, int(round(lane.x0 + margin))), min(mask.shape[1], int(round(lane.x1 - margin)) + 1)
    y = int(round(band.y))
    lo, hi = max(0, y - SATURATION_ROWS), min(mask.shape[0], y + SATURATION_ROWS + 1)
    if b <= a or hi <= lo:
        return False
    return float(mask[lo:hi, a:b].mean()) >= processed.settings.saturation_band_frac


@dataclass(frozen=True)
class RealGelAnalysis:
    image_name: str
    image_sha: str
    data_label: str  # gerçek | sentetik | etiketsiz
    processed: Processed
    lanes: tuple[LaneBox, ...]
    bands: tuple[DetectedBand, ...]
    ladder: Ladder | None
    ladder_lane: int | None
    calibration: Calibration | None
    calibration_note: str
    needs_mapping: bool = False
    evaluation: EvalResult | None = None
    label: GelLabel | None = None
    warnings: tuple[str, ...] = field(default_factory=tuple)
    band_method: str = "Klasik (profil + tepe bulma)"  # how the automatic bands were found (display name)

    def lane_bands(self, lane_index: int) -> list[DetectedBand]:
        return [b for b in self.bands if b.lane == lane_index]

    def estimate(self, band: DetectedBand) -> tuple[float | None, str]:
        if band.lane == self.ladder_lane:
            return None, STATUS_LADDER
        if self.calibration is None:
            return None, STATUS_NONE
        return self.calibration.predict(band.y)

    def table(self) -> pd.DataFrame:
        rows = []
        for li, lane in enumerate(self.lanes):
            for no, band in enumerate(self.lane_bands(li), start=1):
                bp, status = self.estimate(band)
                rows.append({"Şerit": lane.name, "Merdiven şeridi": li == self.ladder_lane, "Bant no": no,
                             "y (px)": round(band.y, 2), "Göreli yoğunluk": round(band.intensity, 3),
                             "Tahmini bp": None if bp is None else int(round(bp)), "Kalibrasyon durumu": status,
                             "Manuel": band.manual, "Merdiven": self.ladder.name if self.ladder else "—",
                             "Doygun": band_saturated(self.processed, lane, band)})
        return pd.DataFrame(rows, columns=TABLE_COLUMNS)


def calibrate(bands: Sequence[DetectedBand], ladder: Ladder | None, ladder_lane: int | None,
              mapping: Sequence[tuple[float, int | None]] | None, method: str, min_linear: int,
              min_quadratic: int) -> tuple[Calibration | None, str, bool]:
    """(calibration, note, needs manual mapping)."""
    if ladder is None:
        return None, "Merdiven seçilmedi: kalibrasyon pasif, bp tahmini yapılmaz.", False
    if ladder_lane is None:
        return None, "Merdiven şeridi işaretlenmedi: şerit tablosunda bir şeridi 'Merdiven' olarak seçin.", False
    ys = [b.y for b in bands if b.lane == ladder_lane]
    try:
        pairs = validate_pairs(mapping, ladder.bands_bp) if mapping is not None else auto_pairs(ys, ladder.bands_bp)
    except CalibrationError as exc:
        return None, str(exc), mapping is None
    try:
        cal = fit_method(pairs, method, min_linear, min_quadratic, ladder.name)
    except CalibrationError as exc:
        return None, str(exc), False
    return cal, f"Kalibrasyon: {len(pairs)} nokta, {METHOD_LABELS[method]}.", False


def analyse(*, image_name: str, image_sha: str, processed: Processed, lanes: Sequence[LaneBox],
            bands: Sequence[DetectedBand], ladder: Ladder | None, mapping: Sequence[tuple[float, int | None]] | None,
            label: GelLabel | None, tolerance_px: float, min_linear: int = 3, min_quadratic: int = 5,
            warnings: Sequence[str] = (), method: str = METHOD_LINEAR,
            band_method: str = "Klasik (profil + tepe bulma)") -> RealGelAnalysis:
    ladder_lanes = [i for i, lane in enumerate(lanes) if lane.is_ladder]
    extra = list(warnings)
    if len(ladder_lanes) > 1:
        extra.append("Birden çok şerit 'Merdiven' işaretli; ilki kullanıldı.")
    ladder_lane = ladder_lanes[0] if ladder_lanes else None
    n_sat = sum(band_saturated(processed, lanes[b.lane], b) for b in bands if 0 <= b.lane < len(lanes))
    if n_sat:
        extra.append(f"{n_sat} bant doygun (kırpılmış) piksel içeriyor: bu bantların konumu ve yoğunluğu güvenilmez; "
                     "mümkünse daha kısa pozlamayla yeniden çekin. Tabloda 'Doygun' sütununda işaretli.")
    elif processed.saturated_frac > 0.001:
        extra.append(f"Görüntüde doygun piksel var (jel bölgesinin %{100 * processed.saturated_frac:.2f}'si).")
    cal, note, needs = calibrate(bands, ladder, ladder_lane, mapping, method, min_linear, min_quadratic)
    evaluation = None
    if label is not None:
        evaluation = evaluate(transform_label(label, processed.to_processed), lanes, bands, tolerance_px)
    return RealGelAnalysis(
        image_name=image_name, image_sha=image_sha, data_label=label.label if label else DATA_UNLABELLED,
        processed=processed, lanes=tuple(lanes), bands=tuple(bands), ladder=ladder, ladder_lane=ladder_lane,
        calibration=cal, calibration_note=note, needs_mapping=needs, evaluation=evaluation, label=label,
        warnings=tuple(extra), band_method=band_method)


_ASCII = str.maketrans("ŞşİıĞğÜüÖöÇç", "SsIiGgUuOoCc")


def lane_tag(name: str) -> str:
    """Text drawn on the overlay for a lane: its lane-table name ("Şerit 4" -> "4"; others in ASCII,
    because OpenCV's font has no Turkish letters), at most 12 characters."""
    m = re.fullmatch(r"\s*Şerit\s+(\S+)\s*", name)
    if m:
        return m.group(1)
    return name.translate(_ASCII).encode("ascii", "replace").decode("ascii").strip()[:12] or "?"


def spread_labels(ys: Sequence[float], step: float, bottom: float) -> list[float]:
    """Label centres for sorted band ys, at least ``step`` apart (no overlap), as close to their band as possible:
    pushed down where bands are closer than one text row, then back up from ``bottom`` if needed. Drawing only."""
    centres = list(ys)
    for i in range(1, len(centres)):
        centres[i] = max(centres[i], centres[i - 1] + step)
    if centres and centres[-1] > bottom:
        centres[-1] = bottom
        for i in range(len(centres) - 2, -1, -1):
            centres[i] = min(centres[i], centres[i + 1] - step)
    return centres


def label_ladder(rgb: np.ndarray, lane: LaneBox, ladder_bands: Sequence[DetectedBand],
                 pairs: Sequence[tuple[float, int]]) -> np.ndarray:
    """Drawing only: write the mapped bp next to each ladder band ("–" if the band is not mapped).

    ``pairs`` = (y, bp) used by the calibration. Text goes right of the ladder lane, or left of it when the lane is
    at the right edge. The model input and all measurements are untouched (returns a new image).
    """
    import cv2

    out = rgb.copy()
    h, w = out.shape[:2]
    scale = float(min(1.0, max(0.35, 0.45 * h / 900)))
    thick = 1 if scale < 0.6 else 2
    color = (255, 210, 0)
    font = cv2.FONT_HERSHEY_SIMPLEX
    items = []
    for band in sorted(ladder_bands, key=lambda b: b.y):
        bp = next((p for y, p in pairs if abs(y - band.y) < 0.01), None)
        # OpenCV's font has no en dash: an unmapped band gets a drawn dash of the same width as "00".
        text = "00" if bp is None else str(bp)
        (tw, th), _ = cv2.getTextSize(text, font, scale, thick)
        items.append((band.y, bp, text, tw, th))
    if not items:
        return out
    th = max(i[4] for i in items)
    step = th + 4  # text rows never overlap: at least this far apart (centre to centre)
    centres = spread_labels([y for y, *_ in items], step, h - 1 - th / 2)
    moved = any(abs(c - y) > 0.5 for c, (y, *_) in zip(centres, items))
    gap = 14 if moved else 5  # room for the thin leader lines when a label was moved
    tw_max = max(i[3] for i in items)
    right = int(lane.x1) + gap + tw_max < w
    for c, (y, bp, text, tw, _) in zip(centres, items):
        x = int(lane.x1) + gap if right else max(0, int(lane.x0) - gap - tw)
        yc, yb = int(round(c)), int(round(y))
        if abs(c - y) > 0.5:  # thin line from the band to its moved label
            edge, near = (int(lane.x1), x - 2) if right else (int(lane.x0) - 1, x + tw + 2)
            cv2.line(out, (edge, yb), (near, yc), color, 1, cv2.LINE_AA)
        if bp is None:
            cv2.line(out, (x, yc), (x + tw, yc), (0, 0, 0), thick + 2, cv2.LINE_AA)
            cv2.line(out, (x, yc), (x + tw, yc), color, thick, cv2.LINE_AA)
            continue
        base = int(round(c + th / 2))
        cv2.putText(out, text, (x, base), font, scale, (0, 0, 0), thick + 2, cv2.LINE_AA)
        cv2.putText(out, text, (x, base), font, scale, color, thick, cv2.LINE_AA)
    return out


def overlay(processed: np.ndarray, lanes: Sequence[LaneBox], bands: Sequence[DetectedBand],
            ladder_lane: int | None) -> np.ndarray:
    """RGB image with lane boxes and band marks (auto: cyan, manual: magenta, ladder lane: yellow box)."""
    import cv2

    gray = np.clip(processed * 255.0, 0, 255).astype(np.uint8)
    rgb = cv2.cvtColor(gray, cv2.COLOR_GRAY2RGB)
    h = rgb.shape[0]
    for i, lane in enumerate(lanes):
        color = (255, 210, 0) if i == ladder_lane else (90, 160, 255)
        cv2.rectangle(rgb, (int(lane.x0), 0), (int(lane.x1) - 1, h - 1), color, 1)
        cv2.putText(rgb, lane_tag(lane.name), (int(lane.x0) + 2, 12), cv2.FONT_HERSHEY_SIMPLEX, 0.4, color, 1, cv2.LINE_AA)
    for band in bands:
        lane = lanes[band.lane]
        color = (255, 0, 255) if band.manual else (0, 255, 255)
        y = int(round(band.y))
        cv2.line(rgb, (int(lane.x0) - 3, y), (int(lane.x0) - 1, y), color, 1)
        cv2.line(rgb, (int(lane.x1), y), (int(lane.x1) + 2, y), color, 1)
    return rgb
