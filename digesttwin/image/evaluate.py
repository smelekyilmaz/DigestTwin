"""Compare detected bands with a label file (pixel tolerance, Hungarian matching).

1. Label lanes are paired with detected lanes by centre distance (Hungarian;
   a pair counts only if the centres are closer than half the label lane width).
2. In each paired lane, bands are matched by |Δy| with the Hungarian
   algorithm; a match counts only if |Δy| <= tolerance (cost above tolerance
   = "no match", so matches are never forced).
3. TP / FP / FN, precision, recall, F1. Results keep the data label
   (gerçek / sentetik) so the two are always reported separately.

Lane-independent band metric (reported NEXT TO the lane-based one, never instead of it):
a detected band is the horizontal segment [lane.x0, lane.x1] at its y; a label band is the
point (centre of its label lane, y). They may pair if the label x lies inside the detected
segment (± tolerance) and |Δy| <= tolerance; maximum one-to-one pairing (Hungarian, cost |Δy|).
Lane pairing plays no role, so a merged or missed lane assignment does not by itself zero
the score; one detected band can still match only one label band.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, replace

import numpy as np
from scipy.optimize import linear_sum_assignment

from digesttwin.image.bands import DetectedBand
from digesttwin.image.labels import GelLabel, LabelBand, LabelLane
from digesttwin.image.lanes import LaneBox


@dataclass(frozen=True)
class Counts:
    tp: int
    fp: int
    fn: int

    @property
    def precision(self) -> float | None:
        return self.tp / (self.tp + self.fp) if self.tp + self.fp else None

    @property
    def recall(self) -> float | None:
        return self.tp / (self.tp + self.fn) if self.tp + self.fn else None

    @property
    def f1(self) -> float | None:
        p, r = self.precision, self.recall
        return 2 * p * r / (p + r) if p and r else (0.0 if p is not None and r is not None else None)


@dataclass(frozen=True)
class EvalResult:
    data_label: str
    tolerance_px: float
    tp: int
    fp: int
    fn: int
    lane_pairs: tuple[tuple[int, int], ...]  # (label lane index, detected lane index)
    band_free: Counts | None = None  # lane-independent band metric (see module docstring)

    @property
    def precision(self) -> float | None:
        return self.tp / (self.tp + self.fp) if self.tp + self.fp else None

    @property
    def recall(self) -> float | None:
        return self.tp / (self.tp + self.fn) if self.tp + self.fn else None

    @property
    def f1(self) -> float | None:
        p, r = self.precision, self.recall
        return 2 * p * r / (p + r) if p and r else (0.0 if p is not None and r is not None else None)


def match_within(a: Sequence[float], b: Sequence[float], tolerance: float) -> list[tuple[int, int]]:
    """Maximum number of pairs with |a_i - b_j| <= tolerance (then smallest total distance)."""
    if not len(a) or not len(b):
        return []
    cost = np.abs(np.subtract.outer(np.asarray(a, float), np.asarray(b, float)))
    big = tolerance * (len(a) + len(b) + 1) + 1.0
    cost = np.where(cost <= tolerance, cost, big)
    rows, cols = linear_sum_assignment(cost)
    return [(int(r), int(c)) for r, c in zip(rows, cols) if cost[r, c] <= tolerance]


def match_bands_free(label: GelLabel, lanes: Sequence[LaneBox], bands: Sequence[DetectedBand],
                     tolerance_px: float) -> Counts:
    """Lane-independent band metric; ``label`` in processed coordinates."""
    truth = [(lane.center, b.y) for lane in label.lanes for b in lane.bands]
    found = [(lanes[b.lane].x0, lanes[b.lane].x1, b.y) for b in bands if 0 <= b.lane < len(lanes)]
    if not truth or not found:
        return Counts(0, len(bands), len(truth))
    big = tolerance_px * (len(truth) + len(found) + 1) + 1.0
    cost = np.full((len(truth), len(found)), big)
    for i, (tx, ty) in enumerate(truth):
        for j, (x0, x1, fy) in enumerate(found):
            dy = abs(ty - fy)
            if dy <= tolerance_px and x0 - tolerance_px <= tx <= x1 + tolerance_px:
                cost[i, j] = dy
    rows, cols = linear_sum_assignment(cost)
    tp = int(sum(cost[r, c] <= tolerance_px for r, c in zip(rows, cols)))
    return Counts(tp, len(bands) - tp, len(truth) - tp)


def transform_label(label: GelLabel, to_processed) -> GelLabel:
    """Move label coordinates (original pixels) into the processed frame (crop/rotation)."""
    lanes = []
    for lane in label.lanes:
        mid_y = float(np.mean([b.y for b in lane.bands])) if lane.bands else 0.0
        cx, _ = to_processed(lane.center, mid_y)
        half = (lane.x1 - lane.x0) / 2.0
        bands = tuple(LabelBand(to_processed(lane.center, b.y)[1], b.bp) for b in lane.bands)
        lanes.append(LabelLane(lane.name, cx - half, cx + half, bands))
    return replace(label, lanes=tuple(lanes))


def evaluate(label: GelLabel, lanes: Sequence[LaneBox], bands: Sequence[DetectedBand], tolerance_px: float) -> EvalResult:
    """``label`` must already be in processed coordinates (see transform_label)."""
    lane_pairs: list[tuple[int, int]] = []
    if label.lanes and lanes:
        cost = np.array([[abs(ll.center - dl.center) for dl in lanes] for ll in label.lanes])
        rows, cols = linear_sum_assignment(cost)
        lane_pairs = [(int(r), int(c)) for r, c in zip(rows, cols)
                      if cost[r, c] <= (label.lanes[r].x1 - label.lanes[r].x0) / 2.0]
    tp = 0
    for li, di in lane_pairs:
        truth = [b.y for b in label.lanes[li].bands]
        found = [b.y for b in bands if b.lane == di]
        tp += len(match_within(truth, found, tolerance_px))
    total_truth = sum(len(lane.bands) for lane in label.lanes)
    return EvalResult(label.label, tolerance_px, tp, len(bands) - tp, total_truth - tp, tuple(lane_pairs),
                      match_bands_free(label, lanes, bands, tolerance_px))
