"""DigestTwin U-Net (v2) bands: mask -> DetectedBand (no torch needed), model load (skipped without torch)."""

from __future__ import annotations

import importlib.util
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

from digesttwin.exceptions import ConfigError
from digesttwin.image.lanes import LaneBox
from digesttwin.image.settings import BandSettings, LaneSettings, UnetSettings, load_image_config
from digesttwin.image.unet_bands import (METHOD_LABELS, METHOD_UNET, bands_from_mask, lanes_from_mask, model_path,
                                         unet_status)

ROOT = Path(__file__).resolve().parents[1]
SETTINGS = BandSettings(ignore_top_frac=0.0, edge_margin_px=0)
UNET = UnetSettings()


def _gel(h: int = 200, w: int = 100) -> tuple[np.ndarray, np.ndarray]:
    return np.zeros((h, w), np.float32), np.zeros((h, w), np.uint8)


def _paint(img: np.ndarray, mask: np.ndarray, y0: int, y1: int, x0: int, x1: int, value: float = 0.8) -> None:
    img[y0:y1, x0:x1] = value
    mask[y0:y1, x0:x1] = 1


def test_two_rectangles_give_two_bands_at_their_centres() -> None:
    img, mask = _gel()
    _paint(img, mask, 50, 55, 10, 40)  # rows 50..54 -> centre 52
    _paint(img, mask, 120, 126, 10, 40, 0.4)  # rows 120..125 -> centre 122.5
    bands = bands_from_mask(mask, img, [LaneBox(10, 40, "1")], SETTINGS, UNET)
    assert [round(b.y, 2) for b in bands] == [52.0, 122.5]
    assert all(b.lane == 0 and not b.manual for b in bands)
    assert max(b.intensity for b in bands) == pytest.approx(1.0)
    assert bands[0].intensity > bands[1].intensity  # brighter band, larger area


def test_bands_follow_lanes() -> None:
    img, mask = _gel()
    _paint(img, mask, 60, 65, 10, 40)
    _paint(img, mask, 90, 95, 60, 90)
    lanes = [LaneBox(10, 40, "1"), LaneBox(60, 90, "2")]
    bands = bands_from_mask(mask, img, lanes, SETTINGS, UNET)
    assert [(b.lane, round(b.y)) for b in bands] == [(0, 62), (1, 92)]


def test_small_specks_and_thin_rows_are_not_bands() -> None:
    img, mask = _gel()
    _paint(img, mask, 70, 75, 10, 13)  # covers 3 of 18 centre columns (< 0.3)
    _paint(img, mask, 100, 101, 10, 40)  # a single row (< min_band_rows = 2)
    assert bands_from_mask(mask, img, [LaneBox(10, 40, "1")], SETTINGS, UNET) == []


def test_well_zone_and_edge_rule_apply() -> None:
    img, mask = _gel()
    _paint(img, mask, 4, 8, 10, 40)  # in the well zone
    _paint(img, mask, 190, 195, 10, 40)  # near the bottom edge
    _paint(img, mask, 100, 105, 10, 40)
    settings = replace(SETTINGS, ignore_top_frac=0.06, edge_margin_px=10)
    bands = bands_from_mask(mask, img, [LaneBox(10, 40, "1")], settings, UNET)
    assert [round(b.y) for b in bands] == [102]


def test_mask_must_match_image() -> None:
    img, _ = _gel()
    with pytest.raises(ValueError):
        bands_from_mask(np.zeros((10, 10), np.uint8), img, [LaneBox(10, 40, "1")], SETTINGS, UNET)


def test_config_and_labels() -> None:
    cfg = load_image_config()
    assert cfg.unet.default_method == "unetpp_v16"  # V16.1 is the default since v16-entegrasyon
    assert cfg.unet.model_file == "models/digesttwin_unet_v2.pt"  # v2 (experiments) unchanged
    assert cfg.unet.v16_model_file == "models/digesttwin_unetpp_v16_1.pt"
    assert METHOD_LABELS[METHOD_UNET] == "DigestTwin U-Net (v2)"
    assert METHOD_LABELS["unetpp_v16"] == "DigestTwin V16.1 (U-Net++)"
    with pytest.raises(ConfigError):
        UnetSettings(default_method="gelgenie")
    with pytest.raises(ConfigError):
        UnetSettings(input="other")


def test_status_reports_missing_model() -> None:
    ok, reason = unet_status(UnetSettings(model_file="models/yok.pt"))
    assert not ok and reason


LANES = LaneSettings(merge_gap_px=3, min_width_frac=0.02)


def test_lanes_are_column_union_of_band_blobs() -> None:
    _, mask = _gel(200, 300)
    mask[40:46, 20:60] = 1  # lane 1: two blobs with slightly different x ranges
    mask[90:96, 25:65] = 1
    mask[60:66, 120:160] = 1  # lane 2
    mask[50:56, 220:262] = 1  # lane 3
    result = lanes_from_mask(mask, LANES, UNET)
    assert [(l.x0, l.x1, l.name) for l in result.lanes] == [(20, 65, "Şerit 1"), (120, 160, "Şerit 2"),
                                                           (220, 262, "Şerit 3")]
    assert not result.warnings


def test_small_blobs_close_gaps_and_narrow_runs() -> None:
    _, mask = _gel(200, 300)
    mask[40:46, 20:60] = 1
    mask[40:46, 62:100] = 1  # 2 px gap: two lane-wide bands side by side -> two lanes (centre rule)
    mask[100:104, 150:155] = 1  # 20 px blob (< lane_min_area_px 30): dropped
    mask[100:140, 200:204] = 1  # 4 px wide (< 2 % of 300 = 6): not a lane
    result = lanes_from_mask(mask, LANES, UNET)
    assert [(l.x0, l.x1) for l in result.lanes] == [(20, 60), (62, 100)]
    old = lanes_from_mask(mask, LANES, replace(UNET, lane_method="column_union"))
    assert [(l.x0, l.x1) for l in old.lanes] == [(20, 100)]  # old rule: 2 px gap (<= merge_gap_px 3) joins them


def test_expected_lane_count_and_empty_mask() -> None:
    _, mask = _gel(200, 300)
    mask[40:60, 20:60] = 1  # strongest
    mask[40:46, 120:160] = 1
    mask[40:50, 220:260] = 1
    two = lanes_from_mask(mask, LaneSettings(expected=2), UNET)
    assert [(l.x0, l.x1) for l in two.lanes] == [(20, 60), (220, 260)] and two.warnings
    assert len(lanes_from_mask(mask, LaneSettings(expected=5), UNET).warnings) == 1
    empty = lanes_from_mask(np.zeros((50, 50), np.uint8), LANES, UNET)
    assert empty.lanes == () and empty.warnings


HAS_TORCH = importlib.util.find_spec("torch") is not None
HAS_MODEL = model_path(UNET).is_file()


@pytest.mark.skipif(not (HAS_TORCH and HAS_MODEL), reason="torch kurulu değil veya models/digesttwin_unet_v2.pt yok")
def test_model_loads_and_predicts_mask_of_same_size() -> None:
    import gel_model

    assert gel_model.ESIK == 0.5
    rng = np.random.default_rng(0)
    image = rng.random((70, 53)).astype(np.float32)  # not a multiple of 16: padding is cropped back
    prob = gel_model.predict_probability(image, tta=False)
    mask = gel_model.predict_mask(image, tta=False)
    assert prob.shape == mask.shape == (70, 53)
    assert prob.min() >= 0.0 and prob.max() <= 1.0
    assert set(np.unique(mask)) <= {0, 1} and mask.dtype == np.uint8
