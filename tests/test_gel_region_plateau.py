"""Gel region edge rule "plato" (2026-12-26, pPSU bug): a row of bands is not a slab edge; real edges still are."""

from __future__ import annotations

from dataclasses import replace

import numpy as np

from digesttwin.image.bands import edge_limits
from digesttwin.image.preprocess import find_gel_region, preprocess
from digesttwin.image.settings import PreprocessSettings, load_image_config

OLD = PreprocessSettings(gel_region="auto", median_ksize=0)  # code default: old rule
NEW = replace(OLD, gel_edge_rule="plato")


def _gradient_gel_with_band_rows() -> np.ndarray:
    """No slab edge, modelled on the pPSU row profile: the background darkens from top (0.31) to 0.238, the bottom
    110 rows are a little darker (0.216); a faint row of bands across most lanes sits at y 446–458 (it lifts the row
    median for a few rows only); two lanes have bands below it (y 495, 540)."""
    h, w = 572, 594
    col = np.empty(h, np.float32)
    col[:462] = np.linspace(0.31, 0.238, 462)
    col[462:] = 0.216
    img = np.tile(col[:, None], (1, w))
    for y in (100, 180, 230, 300, 360):
        for x0 in range(10, w - 60, 85):
            img[y - 4:y + 4, x0:x0 + 60] = 0.7
    for x0 in range(10, w - 60, 85):
        img[446:458, x0:x0 + 60] = 0.30
    for y in (495, 540):
        for x0 in (10, 520):
            img[y - 4:y + 4, x0:x0 + 60] = 0.7
    return img


def _slab() -> np.ndarray:
    """Dark surround (0.02), grey slab x 100–300, y 40–360 (0.3), bright bands in two lanes."""
    img = np.full((400, 400), 0.02, np.float32)
    img[40:360, 100:300] = 0.3
    for x0 in (140, 220):
        img[150:156, x0:x0 + 30] = 0.8
    return img


def test_old_rule_takes_a_row_of_bands_for_the_bottom_edge() -> None:
    box, _ = find_gel_region(_gradient_gel_with_band_rows(), OLD)
    assert box is not None and box[3] < 460  # the bottom ~20 % is blanked: the reported bug (kept as the old rule)


def test_plateau_rule_keeps_the_whole_gel_and_the_bands_near_the_bottom() -> None:
    img = _gradient_gel_with_band_rows()
    box, note = find_gel_region(img, NEW)
    assert box is None and "dar tümsek" in note
    out = preprocess(img, NEW)
    assert out.gel_region is None and out.image[540, 30] > 0.5  # the lowest band is not painted over
    lo, hi = edge_limits(img.shape[0], out.gel_region, 30)
    assert lo <= 540 <= hi


def test_plateau_rule_still_finds_a_real_slab_edge() -> None:
    old, _ = find_gel_region(_slab(), OLD)
    new, _ = find_gel_region(_slab(), NEW)
    assert new is not None and new == old  # dark surround stays outside, as before


def test_app_config_uses_the_plateau_rule_and_the_old_rule_stays_selectable() -> None:
    cfg = load_image_config()
    assert cfg.preprocess.gel_edge_rule == "plato" and cfg.preprocess.gel_plateau_frac == 0.5
    assert PreprocessSettings().gel_edge_rule == "eski"  # settings built in code (Deney 6, older scripts): old rule
    import pytest

    from digesttwin.exceptions import ConfigError
    with pytest.raises(ConfigError):
        PreprocessSettings(gel_edge_rule="yok")
