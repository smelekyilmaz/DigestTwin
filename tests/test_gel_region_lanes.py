"""Gel region (a), lane splitting / percentile profile (b), inversion (c), saturation (d) on hand-made images."""

from __future__ import annotations

from dataclasses import replace

import numpy as np

from digesttwin.image.analysis import band_saturated
from digesttwin.image.bands import DetectedBand
from digesttwin.image.lanes import LaneBox, detect_lanes
from digesttwin.image.preprocess import find_gel_region, needs_invert, preprocess
from digesttwin.image.settings import LaneSettings, PreprocessSettings

PRE = PreprocessSettings(gel_region="auto", median_ksize=0)


def _slab(bands: bool = True) -> np.ndarray:
    """Dark surround (0.02), grey slab x 100–300, y 40–360 (0.3), bright bands in two lanes."""
    img = np.full((400, 400), 0.02, np.float32)
    img[40:360, 100:300] = 0.3
    if bands:
        for x0 in (140, 220):
            img[150:156, x0:x0 + 30] = 0.8
    return img


def test_gel_region_found_with_margin() -> None:
    box, note = find_gel_region(_slab(), PRE)
    m = round(400 * PRE.gel_margin_frac)  # 6 px
    assert box is not None and abs(box[0] - (100 + m)) <= 3 and abs(box[2] - (300 - m)) <= 3
    assert abs(box[1] - (40 + m)) <= 3 and abs(box[3] - (360 - m)) <= 3 and "jel bölgesi" in note


def test_ramp_is_not_a_gel_edge() -> None:
    ramp = np.tile(np.linspace(0.1, 0.6, 400, dtype=np.float32), (400, 1))
    box, note = find_gel_region(ramp, PRE)
    assert box is None and "bulunamadı" in note


def test_surround_is_blanked_so_slab_edges_are_not_lanes() -> None:
    out = preprocess(_slab(), PRE)
    assert out.gel_region is not None and not out.inverted
    lanes = detect_lanes(out.image, LaneSettings()).lanes
    assert [round(lane.center) for lane in lanes] == [155, 235]  # the two band lanes, no lane at the slab edges


def test_inversion_ignores_surround_and_gradients() -> None:
    light = 1.0 - _slab()  # dark bands on a light slab, light surround
    assert needs_invert(light)[0]
    assert not needs_invert(_slab())[0]  # bright bands on a dark slab, even though the surround is darker


def test_split_packed_lanes_but_not_a_single_lane() -> None:
    img = np.zeros((200, 300), np.float32)
    img[50:150, 100:130] = 0.6
    img[50:150, 134:164] = 0.6  # 4 px gap: merged by the threshold, split at the valley
    img[50:150, 200:244] = 0.6
    img[50:150, 220:224] = 0.45  # shallow dip inside one lane: must not split
    s = LaneSettings(projection="percentile", projection_pct=97, split_spacing_frac=0.03, split_prominence_frac=0.5)
    centers = [round(lane.center) for lane in detect_lanes(img, s).lanes]
    assert len(centers) == 3 and centers[0] < 132 < centers[1] < 200 < centers[2]
    assert len(detect_lanes(img, replace(s, split_spacing_frac=0.0)).lanes) == 2  # without splitting: merged


def test_percentile_profile_keeps_single_band_lane() -> None:
    img = np.zeros((400, 200), np.float32)
    img[20:380, 30:60] = 0.5  # lane full of signal
    img[200:206, 120:150] = 0.5  # lane with ONE band (1.5 % of the rows)
    assert len(detect_lanes(img, LaneSettings(projection="mean")).lanes) == 1
    assert len(detect_lanes(img, LaneSettings(projection="percentile", projection_pct=99)).lanes) == 2


def test_saturated_band_is_marked_single_pixel_is_not() -> None:
    img = _slab()
    img[150:156, 140:170] = 1.0  # clipped band in lane 1
    img[152, 235] = 1.0  # one hot pixel in lane 2's band
    out = preprocess(img, PRE)
    lanes = [LaneBox(140, 170, "1"), LaneBox(220, 250, "2")]
    assert band_saturated(out, lanes[0], DetectedBand(0, 152.5, 1.0))
    assert not band_saturated(out, lanes[1], DetectedBand(1, 152.5, 1.0))
    assert out.saturated_frac > 0
