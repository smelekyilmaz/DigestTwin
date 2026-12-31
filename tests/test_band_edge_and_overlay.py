"""HATA 1: a peak at the gel region's top/bottom edge is not a band (edge_margin_px).
HATA 2: the result overlay labels each lane with its lane-table name, not its list position."""

from __future__ import annotations

from dataclasses import replace
from pathlib import Path

import cv2
import numpy as np
import pytest

from digesttwin.image.analysis import lane_tag, overlay
from digesttwin.image.bands import DetectedBand, detect_bands, edge_limits
from digesttwin.image.lanes import LaneBox
from digesttwin.image.loader import load_image
from digesttwin.image.preprocess import preprocess
from digesttwin.image.settings import load_image_config

CFG = load_image_config()
ROOT = Path(__file__).resolve().parents[1]
DEV_IMAGE = ROOT / "data" / "gels" / "gelgenie" / "nathan_gels" / "images" / "UVP01941May142019.jpg"


def _gel_with_edge(height: int = 300) -> np.ndarray:
    """Dark gel, one real band at y = 150 and a bright step in the last rows (the gel edge)."""
    img = np.full((height, 100), 0.05, np.float32)
    rows = np.arange(height)[:, None]
    img += 0.6 * np.exp(-((rows - 150) ** 2) / (2 * 3.0 ** 2)).astype(np.float32)
    img[height - 6:, :] = 0.7
    return img


def test_edge_peak_is_a_band_only_without_the_margin() -> None:
    img = _gel_with_edge()
    lane = [LaneBox(20, 80, "Şerit 1")]
    with_edge = detect_bands(img, lane, replace(CFG.bands, edge_margin_px=0))
    assert any(b.y > 290 for b in with_edge)  # the step at the bottom edge is reported (the bug)
    fixed = detect_bands(img, lane, replace(CFG.bands, edge_margin_px=10))
    assert [round(b.y) for b in fixed] == [150]  # the real band stays


def test_margin_is_measured_from_the_gel_region_not_the_image() -> None:
    assert edge_limits(300, None, 10) == (10, 289)
    assert edge_limits(300, (0, 40, 100, 260), 10) == (50, 249)
    img = _gel_with_edge()
    img[230:, :] = 0.05  # the region ends at 240: move the step there
    img[234:240, :] = 0.7
    lane = [LaneBox(20, 80, "Şerit 1")]
    s = replace(CFG.bands, edge_margin_px=10)
    assert any(abs(b.y - 237) < 4 for b in detect_bands(img, lane, s))  # whole image: 237 is far from 299
    assert [round(b.y) for b in detect_bands(img, lane, s, (0, 0, 100, 240))] == [150]


def test_edge_margin_comes_from_config() -> None:
    assert isinstance(CFG.bands.edge_margin_px, int) and CFG.bands.edge_margin_px >= 0


@pytest.mark.skipif(not DEV_IMAGE.exists(), reason="GelGenie geliştirme görüntüsü yok (data/gels/gelgenie/).")
def test_dev_evidence_gel_edge_is_not_a_band() -> None:
    # The team's manual test 04 (development set): manual lane x 820–880 gave a band at y = 1018.54 (height 1024)
    img = load_image(DEV_IMAGE.read_bytes(), DEV_IMAGE.name, CFG.limits)
    processed = preprocess(img.gray, CFG.preprocess)
    lane = [LaneBox(820, 880, "Şerit 4", manual=True)]
    before = detect_bands(processed.image, lane, replace(CFG.bands, edge_margin_px=0), processed.gel_region)
    after = detect_bands(processed.image, lane, CFG.bands, processed.gel_region)
    assert any(b.y > 1010 for b in before)
    assert not any(b.y > 1010 for b in after) and len(after) == len(before) - 1


def test_lane_tag_uses_the_table_name() -> None:
    assert lane_tag("Şerit 4") == "4" and lane_tag("Şerit 12") == "12"
    assert lane_tag("Merdiven ş") == "Merdiven s"  # OpenCV font: ASCII only


def test_overlay_draws_the_lane_table_names(monkeypatch: pytest.MonkeyPatch) -> None:
    # a manually added "Şerit 4" sits between "Şerit 1" and "Şerit 2" (list position 2 -> used to be drawn as "2")
    lanes = [LaneBox(5, 25, "Şerit 1"), LaneBox(30, 50, "Şerit 4", manual=True), LaneBox(55, 75, "Şerit 2")]
    drawn: list[str] = []
    real = cv2.putText

    def spy(img, text, *args, **kwargs):
        drawn.append(text)
        return real(img, text, *args, **kwargs)

    monkeypatch.setattr(cv2, "putText", spy)
    rgb = overlay(np.zeros((60, 80), np.float32), lanes, [DetectedBand(1, 30.0, 1.0)], ladder_lane=0)
    assert drawn == ["1", "4", "2"] and rgb.shape == (60, 80, 3)
