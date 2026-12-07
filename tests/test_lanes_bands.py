"""Lane and band detection on SYNTHETIC gels (generated from the Stage 3 model).

Acceptance thresholds (regression checks, not real-gel performance):
* "orta" preset (default), tolerance 4 px: precision >= 0.95 and recall >= 0.95.
  Synthetic bands follow the same Gaussian profile the detector expects, so
  near-perfect detection is expected; a drop signals a code regression.
* "zor" preset: no crash, recall >= 0.80 (heavy noise/blur can hide weak bands).
"""

from __future__ import annotations

import numpy as np
import pytest

from digesttwin.image.bands import detect_bands, measure_band
from digesttwin.image.lanes import LaneBox, detect_lanes
from tests.image_helpers import CFG, run_pipeline, synthetic

SEEDS = range(5)


def _totals(results) -> tuple[float, float]:
    tp = sum(r.tp for r in results)
    fp = sum(r.fp for r in results)
    fn = sum(r.fn for r in results)
    return tp / (tp + fp), tp / (tp + fn)


@pytest.mark.parametrize("seed", SEEDS)
def test_lane_count_is_found_automatically(seed: int) -> None:
    gel = synthetic(seed)
    _, lanes, _, _ = run_pipeline(gel, expected=False)
    assert len(lanes.lanes) == len(gel.label.lanes)


def test_bands_match_labels_default_preset() -> None:
    precision, recall = _totals([run_pipeline(synthetic(s))[3] for s in SEEDS])
    assert precision >= 0.95 and recall >= 0.95, (precision, recall)


def test_inverted_image_works() -> None:
    results = [run_pipeline(synthetic(s, invert=True)) for s in SEEDS]
    assert all(r[0].inverted for r in results)
    precision, recall = _totals([r[3] for r in results])
    assert precision >= 0.95 and recall >= 0.95, (precision, recall)


def test_rotated_image_with_rotation_correction() -> None:
    precision, recall = _totals([run_pipeline(synthetic(s, rotation_deg=2.0), rotate_back=-2.0)[3] for s in SEEDS])
    assert precision >= 0.95 and recall >= 0.95, (precision, recall)


def test_hard_preset_does_not_crash() -> None:
    _, recall = _totals([run_pipeline(synthetic(s, "zor"))[3] for s in SEEDS])
    assert recall >= 0.80, recall


def test_expected_lane_count_keeps_strongest() -> None:
    gel = synthetic(0)
    _, lanes, _, _ = run_pipeline(gel)
    img = run_pipeline(gel)[0].image
    from dataclasses import replace
    fewer = detect_lanes(img, replace(CFG.lanes, expected=2))
    assert len(fewer.lanes) == 2 and any("en güçlü 2" in w for w in fewer.warnings)
    more = detect_lanes(img, replace(CFG.lanes, expected=9))
    assert any("Beklenen 9" in w for w in more.warnings)


def test_empty_image_has_no_lanes_and_no_bands() -> None:
    flat = np.full((200, 150), 0.2, np.float32)
    lanes = detect_lanes(flat, CFG.lanes)
    assert lanes.lanes == () and any("Şerit bulunamadı" in w for w in lanes.warnings)
    assert detect_bands(flat, [LaneBox(10, 50, "elle")], CFG.bands) == []


def test_manual_band_is_measured_and_flagged() -> None:
    gel = synthetic(0)
    processed, lanes, bands, _ = run_pipeline(gel)
    first = bands[0]
    manual = measure_band(processed.image, lanes.lanes[first.lane], first.lane, first.y, CFG.bands)
    assert manual.manual and manual.area == pytest.approx(first.area, rel=1e-6)
    assert not any(b.manual for b in bands)
    assert max(b.intensity for b in bands) == pytest.approx(1.0)
