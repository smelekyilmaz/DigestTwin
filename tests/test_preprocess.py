"""Preprocessing: automatic inversion, crop/rotation coordinate transform, flat images."""

from __future__ import annotations

import numpy as np
import pytest

from digesttwin.image.preprocess import needs_invert, preprocess
from digesttwin.image.settings import PreprocessSettings


def _bands(bright_on_dark: bool) -> np.ndarray:
    img = np.full((100, 80), 0.1, np.float32)
    img[30:33, 20:60] = 0.9
    img[60:63, 20:60] = 0.8
    return img if bright_on_dark else 1.0 - img


def test_auto_invert_detects_dark_bands_on_light_background() -> None:
    assert needs_invert(_bands(True))[0] is False
    assert needs_invert(_bands(False))[0] is True
    out = preprocess(_bands(False), PreprocessSettings(invert="auto", median_ksize=0))
    assert out.inverted and out.image[31, 40] > 0.8 and out.image[5, 5] < 0.2
    assert "ters çevrildi" in out.invert_reason


def test_manual_invert_overrides() -> None:
    assert preprocess(_bands(True), PreprocessSettings(invert="on", median_ksize=0)).inverted
    assert not preprocess(_bands(False), PreprocessSettings(invert="off", median_ksize=0)).inverted


def test_crop_and_rotation_matrix_maps_original_points() -> None:
    img = np.zeros((100, 120), np.float32)
    img[40, 70] = 1.0
    out = preprocess(img, PreprocessSettings(crop=(10, 20, 110, 90), invert="off", median_ksize=0))
    assert out.image.shape == (70, 100)
    assert out.to_processed(70, 40) == pytest.approx((60, 20))
    rot = preprocess(img, PreprocessSettings(rotate_deg=90, invert="off", median_ksize=0))
    x, y = rot.to_processed(70, 40)
    assert rot.image[int(round(y)), int(round(x))] > 0.3  # the bright pixel moved where the matrix says


def test_invalid_crop_falls_back_to_whole_image() -> None:
    out = preprocess(np.zeros((50, 50), np.float32), PreprocessSettings(crop=(10, 10, 12, 12), median_ksize=0))
    assert out.image.shape == (50, 50)


def test_flat_image_does_not_crash() -> None:
    out = preprocess(np.full((40, 40), 0.5, np.float32), PreprocessSettings(clahe=True))
    assert np.isfinite(out.image).all()
