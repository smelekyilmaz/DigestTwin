"""Virtual gel model: migration, scale, out-of-range, co-migration, drawing.

All fragment sizes are synthetic. The ladder used here comes from the test
fixture (obviously fake round values), never from real ladder data.
"""

from __future__ import annotations

import io
import math
from pathlib import Path

import matplotlib.image as mpimg
import matplotlib.pyplot as plt
import pandas as pd
import pytest

from digesttwin.exceptions import ConfigError
from digesttwin.gel.ladders import load_ladders
from digesttwin.gel.virtual_gel import (
    FLAG_ABOVE,
    FLAG_BELOW,
    FLAG_IN,
    LIMITATION_NOTE,
    NOTE_UNCUT_CIRCULAR,
    SOURCE_DIGEST,
    SOURCE_GA,
    SOURCE_LADDER,
    GelConfig,
    GelScale,
    GelVisual,
    Lane,
    compute_gel,
    draw_gel,
    group_comigrating,
    load_gel_settings,
    png_bytes,
)

FIXTURE_LADDERS = Path(__file__).parent / "fixtures" / "test_ladder.yaml"
CFG = GelConfig(0.08, 0.92, 0.02)
RANGE = (100.0, 10000.0)


def _gel(*lanes: Lane, ladder=None):
    return compute_gel(list(lanes), ladder, CFG, RANGE, "test aralığı")


def test_config_file_loads_and_is_labelled_as_model() -> None:
    cfg, visual = load_gel_settings()
    assert (cfg.d_top, cfg.d_bottom, cfg.comigration_log10_threshold) == (0.08, 0.92, 0.02)
    assert visual.dpi == 300
    text = (Path(__file__).resolve().parents[1] / "config" / "gel.yaml").read_text(encoding="utf-8")
    assert "Görselleştirme modeli — fiziksel jel parametresi değil" in text
    assert "Görselleştirme varsayımı" in text


def test_invalid_config_rejected() -> None:
    with pytest.raises(ConfigError):
        GelConfig(0.9, 0.1, 0.02)
    with pytest.raises(ConfigError):
        GelConfig(0.08, 0.92, -0.1)
    with pytest.raises(ConfigError):
        GelScale.from_range(100, 1000, CFG, "ters aralık")


def test_model_is_monotonic_and_fits_scale_ends() -> None:
    scale = GelScale.from_range(10000, 100, CFG, "test")
    assert scale.distance(10000) == pytest.approx(0.08)
    assert scale.distance(100) == pytest.approx(0.92)
    sizes = [10000, 5000, 2000, 1000, 500, 200, 100]
    d = [scale.distance(s) for s in sizes]
    assert all(a < b for a, b in zip(d, d[1:]))  # smaller fragment runs further
    # d = a - b*log10(bp): equal log steps -> equal distance steps
    assert scale.distance(1000) == pytest.approx((0.08 + 0.92) / 2)
    assert scale.b == pytest.approx(0.84 / 2) and scale.a == pytest.approx(0.08 + 0.42 * 4)


def test_out_of_range_fragments_flagged_without_position() -> None:
    result = _gel(Lane("A", (20000, 5000, 50), SOURCE_DIGEST))
    lay = result.layouts[0]
    assert lay.above == (20000,) and lay.below == (50,)
    assert [b.members for b in lay.bands] == [(5000,)]
    table = result.table().set_index("Parça (bp)")
    assert table.loc[20000, "Aralık"] == FLAG_ABOVE and table.loc[50, "Aralık"] == FLAG_BELOW
    assert table.loc[5000, "Aralık"] == FLAG_IN
    assert math.isnan(table.loc[20000, "Göç mesafesi (göreli)"]) and math.isnan(table.loc[50, "Göç mesafesi (göreli)"])
    assert "güvenilir değil" in table.loc[50, "Not"]
    assert result.summary()[0] == {"Şerit": "A", "Parça sayısı": 3, "Bant sayısı": 1, "Aralık dışı": 2}


def test_comigration_threshold() -> None:
    # log10(1040/1000) = 0.017 < 0.02 -> one band; log10(1100/1000) = 0.041 -> two bands
    assert group_comigrating([1000, 1040], 0.02) == [(1040, 1000)]
    assert group_comigrating([1000, 1100], 0.02) == [(1100,), (1000,)]
    assert group_comigrating([500, 500], 0.02) == [(500, 500)]  # equal sizes always share a band
    assert group_comigrating([500, 500], 0.0) == [(500,), (500,)]  # threshold 0: strict "<" keeps them apart


def test_comigration_chain_rule() -> None:
    # 1000 -> 1030 (0.0128) -> 1070 (0.0165): neighbours close, ends 0.029 apart -> one chain
    assert group_comigrating([1000, 1030, 1070], 0.02) == [(1070, 1030, 1000)]


def test_comigrating_band_in_table_and_position_is_mean() -> None:
    result = _gel(Lane("A", (3000, 1000, 1040), SOURCE_GA, ("XbaI",)))
    lay = result.layouts[0]
    assert len(lay.bands) == 2 and lay.bands[1].members == (1040, 1000)
    mean = (result.scale.distance(1040) + result.scale.distance(1000)) / 2
    assert lay.bands[1].d == pytest.approx(mean)
    notes = result.table().set_index("Parça (bp)")["Birlikte göç"]
    assert "birlikte göç edebilir" in notes[1000] and "1040 + 1000" in notes[1000]
    assert notes[3000] == ""
    assert sum(result.table()["Parça (bp)"]) == 5040  # every fragment listed once


def test_uncut_circular_lane_has_no_band_only_note() -> None:
    result = _gel(Lane("U", (), SOURCE_DIGEST, ("SmaI",), NOTE_UNCUT_CIRCULAR))
    lay = result.layouts[0]
    assert lay.bands == () and lay.above == () and lay.below == ()
    row = result.table().iloc[0]
    assert row["Not"] == NOTE_UNCUT_CIRCULAR and pd.isna(row["Parça (bp)"])


def test_lane_validation() -> None:
    with pytest.raises(ValueError):
        Lane("x", (100,), "uydurma kaynak")
    with pytest.raises(ValueError):
        Lane("x", (0, 100), SOURCE_DIGEST)


def test_ladder_sets_scale_and_is_first_lane() -> None:
    ladder = load_ladders(FIXTURE_LADDERS).ladders[0]
    result = _gel(Lane("A", (500,), SOURCE_DIGEST), ladder=ladder)
    assert result.layouts[0].lane.source == SOURCE_LADDER
    assert result.layouts[0].lane.fragments == (10000, 1000, 100)
    assert (result.scale.bp_max, result.scale.bp_min) == (10000, 100)
    assert result.scale.source.startswith("Merdiven: Test merdiveni")
    assert result.params["ladder"]["source"] == "sadece test, gerçek merdiven değil"


def test_without_ladder_scale_source_is_visible_range() -> None:
    result = compute_gel([Lane("A", (500,), SOURCE_DIGEST)], None, CFG, (200.0, 5000.0), "fitness.yaml")
    assert (result.scale.bp_min, result.scale.bp_max) == (200.0, 5000.0)
    assert "Merdiven yok" in result.scale.source and "fitness.yaml" in result.scale.source
    assert result.params["scale"]["source"] == result.scale.source
    assert result.params["limitations"] == LIMITATION_NOTE


def test_png_is_valid_and_visual_settings_do_not_change_result() -> None:
    result = _gel(Lane("A", (5000, 1000, 1040, 50), SOURCE_DIGEST), Lane("B", (), SOURCE_GA, (), NOTE_UNCUT_CIRCULAR))
    table_before = result.table().copy()
    params_before = dict(result.params)
    images = []
    for visual in (GelVisual(), GelVisual(brightness=1.8, contrast=0.4, show_band_labels=True)):
        fig = draw_gel(result, visual)
        data = png_bytes(fig, dpi=100)
        plt.close(fig)
        assert data[:8] == b"\x89PNG\r\n\x1a\n"
        assert mpimg.imread(io.BytesIO(data), format="png").ndim == 3  # readable image
        images.append(data)
    assert images[0] != images[1]  # appearance changed ...
    assert result.table().equals(table_before)  # ... computed positions did not
    assert result.params == params_before


def test_png_300_dpi() -> None:
    fig = draw_gel(_gel(Lane("A", (1000,), SOURCE_DIGEST)))
    width_in, height_in = fig.get_size_inches()
    data = png_bytes(fig, dpi=300)
    plt.close(fig)
    height_px, width_px = mpimg.imread(io.BytesIO(data), format="png").shape[:2]
    assert (width_px, height_px) == (round(width_in * 300), round(height_in * 300))
