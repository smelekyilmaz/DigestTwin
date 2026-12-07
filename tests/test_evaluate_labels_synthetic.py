"""Evaluation (Hungarian, tolerance), label files and the synthetic generator."""

from __future__ import annotations

import pytest

from digesttwin.exceptions import ImageError
from digesttwin.gel.virtual_gel import GelConfig
from digesttwin.image.bands import DetectedBand
from digesttwin.image.evaluate import evaluate, match_within
from digesttwin.image.labels import GelLabel, LabelBand, LabelLane, dump_label, parse_label
from digesttwin.image.lanes import LaneBox
from digesttwin.image.synthetic import SYNTHETIC_SOURCE, TEST_LADDER_NAME, SyntheticSettings, generate, load_test_ladder


def test_match_within_maximises_pairs_inside_tolerance() -> None:
    # greedy nearest would pair 10<->11 and leave 14 unmatched; optimum pairs both
    assert sorted(match_within([10.0, 14.0], [11.0, 7.0], 3.0)) == [(0, 1), (1, 0)]
    assert match_within([10.0], [14.0], 4.0) == [(0, 0)]  # boundary: |Δy| == tolerance counts
    assert match_within([10.0], [14.01], 4.0) == []
    assert match_within([], [1.0], 4.0) == []


def _label(*lanes: LabelLane) -> GelLabel:
    return GelLabel("x.png", "test", "sentetik", lanes)


def test_evaluate_counts() -> None:
    label = _label(LabelLane("A", 0, 40, (LabelBand(50), LabelBand(100), LabelBand(150))),
                   LabelLane("B", 60, 100, (LabelBand(80),)))
    lanes = [LaneBox(2, 38, "1"), LaneBox(62, 98, "2")]
    bands = [DetectedBand(0, 51, 1), DetectedBand(0, 120, 1), DetectedBand(1, 80, 1), DetectedBand(1, 200, 1)]
    ev = evaluate(label, lanes, bands, 4)
    assert (ev.tp, ev.fp, ev.fn) == (2, 2, 2)
    assert ev.precision == 0.5 and ev.recall == 0.5 and ev.f1 == 0.5 and ev.data_label == "sentetik"
    assert (ev.band_free.tp, ev.band_free.fp, ev.band_free.fn) == (2, 2, 2)  # same here: lanes are fine


def test_lane_independent_band_metric_survives_merged_lane() -> None:
    # label lanes centred at x 20 and 80; ONE detected lane 0-100 (two lanes merged) with bands at y 50 and 80
    label = _label(LabelLane("A", 0, 40, (LabelBand(50), LabelBand(100), LabelBand(150))),
                   LabelLane("B", 60, 100, (LabelBand(80),)))
    ev = evaluate(label, [LaneBox(0, 100, "1")], [DetectedBand(0, 50, 1), DetectedBand(0, 80, 1)], 4)
    assert (ev.tp, ev.fp, ev.fn) == (0, 2, 4)  # lane-based: centre 50 is 30 px from both label lanes -> no pair
    assert (ev.band_free.tp, ev.band_free.fp, ev.band_free.fn) == (2, 0, 2)  # (20,50) and (80,80) inside 0-100
    # a band outside the detected segment does not match
    far = evaluate(label, [LaneBox(0, 10, "1")], [DetectedBand(0, 80, 1)], 4)
    assert far.band_free.tp == 0


def test_evaluate_without_detections() -> None:
    ev = evaluate(_label(LabelLane("A", 0, 40, (LabelBand(50),))), [], [], 4)
    assert (ev.tp, ev.fp, ev.fn) == (0, 0, 1) and ev.precision is None and ev.recall == 0.0


def test_label_roundtrip_and_validation() -> None:
    gel = generate(SyntheticSettings(seed=3))
    again = parse_label(dump_label(gel.label))
    assert again.label == "sentetik" and again.expert_checked is False
    assert [len(lane.bands) for lane in again.lanes] == [len(lane.bands) for lane in gel.label.lanes]
    with pytest.raises(ImageError, match="TODO"):
        parse_label("goruntu: a.png\nkaynak: 'TODO: Merve'\netiket: gerçek\nseritler: [{x_baslangic: 0, x_bitis: 5}]")
    with pytest.raises(ImageError, match="gerçek veya sentetik"):
        parse_label("goruntu: a.png\nkaynak: k\netiket: referans\nseritler: [{x_baslangic: 0, x_bitis: 5}]")
    with pytest.raises(ImageError, match="eksik"):
        parse_label("goruntu: a.png\netiket: gerçek")


def test_synthetic_is_seeded_and_labelled() -> None:
    a, b, c = (generate(SyntheticSettings(seed=s)) for s in (5, 5, 6))
    assert a.png == b.png and a.png != c.png
    assert a.label.label == "sentetik" and "gerçek jel verisi yerine geçmez" in a.label.source
    assert a.label.source == SYNTHETIC_SOURCE and a.label.ladder == TEST_LADDER_NAME
    assert a.label.lanes[0].name == TEST_LADDER_NAME and len(a.label.lanes[0].bands) == 8


def test_test_ladder_is_marked_fake() -> None:
    ladder = load_test_ladder()
    assert "TEST MERDİVENİ — gerçek değil" in ladder.name and "TEST MERDİVENİ — gerçek değil" in ladder.source


def test_synthetic_from_given_lanes_comigration_and_out_of_range() -> None:
    gel = generate(SyntheticSettings(seed=1), lanes=[("01", (3000, 1000, 1030, 50))], cfg=GelConfig())
    lane = gel.label.lanes[1]
    assert [band.bp for band in lane.bands] == [(3000,), (1030, 1000)]  # co-migrating pair = one band
    assert any("50" in n and "çizilmedi" in n for n in gel.label.notes)
