"""U-Net mask post-processing (model independent, no torch): component removal and splitting touching bands."""

from __future__ import annotations

import numpy as np
import pytest

from digesttwin.image.lanes import LaneBox
from digesttwin.image.settings import BandSettings, UnetSettings
from digesttwin.image.unet_bands import bands_from_mask
from digesttwin.image.unet_post import OFF, PostSettings, clean_mask, split_run

SETTINGS = BandSettings(ignore_top_frac=0.0, edge_margin_px=0)
UNET = UnetSettings()
SPLIT = PostSettings(0, True, 0.1, 3)


def test_clean_mask_removes_only_small_components() -> None:
    mask = np.zeros((50, 50), bool)
    mask[10:20, 10:30] = True  # 200 px
    mask[40:42, 40:42] = True  # 4 px speck
    mask[30, 5] = mask[31, 6] = True  # 2 px, diagonal neighbours: one 8-connected component
    out = clean_mask(mask, PostSettings(min_area_px=5))
    assert out.sum() == 200 and out[10:20, 10:30].all()
    assert clean_mask(mask, PostSettings(min_area_px=2))[30, 5]  # 8-connected: 2 px >= 2 is kept
    assert np.array_equal(clean_mask(mask, OFF), mask)
    assert not clean_mask(np.zeros((5, 5), np.uint8), PostSettings(min_area_px=3)).any()


def test_split_run_cuts_at_the_valley_between_two_peaks() -> None:
    profile = np.array([0.6, 0.8, 0.95, 0.8, 0.55, 0.8, 0.95, 0.8, 0.6])
    assert split_run(profile, SPLIT) == [(0, 4), (4, 9)]  # cut row (lowest point) starts the second piece
    assert split_run(profile, OFF) == [(0, 9)]
    assert split_run(profile, PostSettings(0, True, 0.5, 3)) == [(0, 9)]  # valley not deep enough
    assert split_run(profile, PostSettings(0, True, 0.1, 5)) == [(0, 9)]  # peaks closer than 5 rows


def test_single_peak_is_not_split() -> None:
    profile = np.array([0.6, 0.7, 0.85, 0.95, 0.85, 0.7, 0.6])
    assert split_run(profile, SPLIT) == [(0, 7)]
    assert split_run(np.array([0.9, 0.9]), SPLIT) == [(0, 2)]


def _touching() -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """One merged mask run (rows 50..69) holding two bands; probability peaks at rows 54 and 65."""
    img = np.zeros((200, 100), np.float32)
    mask = np.zeros((200, 100), np.uint8)
    prob = np.zeros((200, 100), np.float32)
    rows = np.arange(50, 70)
    profile = 0.55 + 0.4 * np.maximum(np.exp(-((rows - 54) / 2.5) ** 2), np.exp(-((rows - 65) / 2.5) ** 2))
    mask[50:70, 10:40] = 1
    img[50:70, 10:40] = profile[:, None]
    prob[50:70, 10:40] = profile[:, None]
    return mask, img, prob


def test_touching_bands_become_two_bands_with_split() -> None:
    mask, img, prob = _touching()
    lanes = [LaneBox(10, 40, "1")]
    merged = bands_from_mask(mask, img, lanes, SETTINGS, UNET)
    assert len(merged) == 1
    assert bands_from_mask(mask, img, lanes, SETTINGS, UNET, prob=prob, post=OFF) == merged
    split = bands_from_mask(mask, img, lanes, SETTINGS, UNET, prob=prob, post=SPLIT)
    assert len(split) == 2
    assert split[0].y == pytest.approx(54, abs=1.5) and split[1].y == pytest.approx(65, abs=1.5)


def test_split_without_probability_map_changes_nothing() -> None:
    mask, img, _ = _touching()
    lanes = [LaneBox(10, 40, "1")]
    assert bands_from_mask(mask, img, lanes, SETTINGS, UNET, post=SPLIT) == bands_from_mask(mask, img, lanes, SETTINGS,
                                                                                            UNET)


def test_settings_round_trip_and_labels() -> None:
    post = PostSettings(20, True, 0.05, 8)
    assert PostSettings.from_dict(post.as_dict()) == post
    assert OFF.is_off and OFF.label() == "son işleme yok"
    assert "20 px" in post.label() and "bölme" in post.label()
    assert not PostSettings(10).is_off
