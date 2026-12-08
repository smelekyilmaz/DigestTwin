"""Run the Module 04 pipeline on one gel image and measure it against its label file.

Used by Deney 2/3, the calibration ablation and Deney 5. Pure computation
(same functions as the app); the ladder lane is the detected lane paired with
the label's ladder lane.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field, replace

import numpy as np

from digesttwin.gel.ladders import Ladder
from digesttwin.image.analysis import RealGelAnalysis, analyse
from digesttwin.image.bands import detect_bands
from digesttwin.image.evaluate import evaluate, match_within, transform_label
from digesttwin.image.labels import GelLabel
from digesttwin.image.lanes import detect_lanes
from digesttwin.image.loader import load_image
from digesttwin.image.preprocess import preprocess
from digesttwin.image.settings import ImageConfig


@dataclass
class GelMeasurement:
    analysis: RealGelAnalysis | None
    tp: int = 0
    fp: int = 0
    fn: int = 0
    lanes_found: int = 0
    lanes_expected: int = 0
    calibrated: bool = False
    calibration_note: str = ""
    r2: float | None = None
    loo_mean_pct: float | None = None
    bp_errors_pct: list[float] = field(default_factory=list)  # signed, matched sample bands inside the calibration
    out_of_range: int = 0
    pairs: list[tuple[float, float]] = field(default_factory=list)  # (truth bp, detected y) of matched sample bands


def truth_bp(members: tuple[int, ...]) -> float | None:
    return 10 ** float(np.mean([math.log10(m) for m in members])) if members else None


def measure(png: bytes, name: str, label: GelLabel, ladder: Ladder | None, cfg: ImageConfig,
            expected_lanes: bool = False, rotate_back: float = 0.0) -> GelMeasurement:
    image = load_image(png, name, cfg.limits)
    processed = preprocess(image.gray, replace(cfg.preprocess, rotate_deg=rotate_back))
    lane_settings = replace(cfg.lanes, expected=len(label.lanes) if expected_lanes else None)
    lanes = list(detect_lanes(processed.image, lane_settings).lanes)
    moved = transform_label(label, processed.to_processed)
    # pair label lanes with detected lanes (same rule as evaluate.py)
    pre = evaluate(moved, lanes, detect_bands(processed.image, lanes, cfg.bands, processed.gel_region), cfg.tolerance_px)
    pairs = dict(pre.lane_pairs)
    ladder_label = next((i for i, lane in enumerate(moved.lanes) if lane.name == label.ladder_lane), 0)
    ladder_det = pairs.get(ladder_label)
    lanes = [replace(lane, is_ladder=(i == ladder_det)) for i, lane in enumerate(lanes)]
    bands = detect_bands(processed.image, lanes, cfg.bands, processed.gel_region)
    analysis = analyse(image_name=name, image_sha=image.sha256, processed=processed, lanes=lanes, bands=bands,
                       ladder=ladder if ladder_det is not None else None, mapping=None, label=label,
                       tolerance_px=cfg.tolerance_px, min_linear=cfg.min_points_linear, min_quadratic=cfg.min_points_quadratic)
    ev = analysis.evaluation
    m = GelMeasurement(analysis, ev.tp, ev.fp, ev.fn, len(lanes), len(label.lanes))
    cal = analysis.calibration
    m.calibrated, m.calibration_note = cal is not None, analysis.calibration_note
    if cal is not None:
        m.r2, m.loo_mean_pct = cal.r2, cal.loo_mean_pct
    for li, di in pairs.items():
        if li == ladder_label:
            continue
        truth = moved.lanes[li].bands
        found = [b for b in bands if b.lane == di]
        for ti, fj in match_within([b.y for b in truth], [b.y for b in found], cfg.tolerance_px):
            t = truth_bp(truth[ti].bp)
            if t is None:
                continue
            m.pairs.append((t, found[fj].y))
            if cal is not None:
                bp, _ = cal.predict(found[fj].y)
                if bp is None:
                    m.out_of_range += 1
                else:
                    m.bp_errors_pct.append((bp - t) / t * 100.0)
    return m
