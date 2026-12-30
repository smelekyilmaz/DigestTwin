"""Second UI part (lilac design): Module 01 enzyme table, Module 02 fragment bar, Module 03 gel drawing.

Display only: the values come from the app's own functions (digest, compute_gel); nothing here is recomputed.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from streamlit.testing.v1 import AppTest  # noqa: E402

from digesttwin.digest import digest  # noqa: E402
from digesttwin.gel.virtual_gel import (SOURCE_DIGEST, GelVisual, Lane, compute_gel, draw_gel,  # noqa: E402
                                        load_gel_settings, scale_ticks)
from tests.nav import goto, open_example, open_module_01  # noqa: E402
from ui.sidebar import MODULE_DNA, MODULE_GA, MODULE_GEL, MODULE_HOME  # noqa: E402
from ui.tab1 import PICK_PREFIX, SEARCH_KEY, cut_counts  # noqa: E402
from ui.tab2 import fragment_bar  # noqa: E402
from ui.tab3 import band_rows  # noqa: E402

APP = str(Path(__file__).resolve().parents[1] / "app.py")
T = 60
SEQ = "AAAATCTAGAAAAA"  # XbaI once, SmaI never


def _cells(at: AppTest) -> list[str]:
    return [h.proto.body for h in at.get("html") if 'class="dt-td"' in h.proto.body]


def test_cut_count_column_dash_without_dna_and_zero_for_no_cut() -> None:
    at = open_module_01(APP, timeout=T)
    assert not at.exception, [e.value for e in at.exception]
    assert '<span class="dt-td">—</span>' in _cells(at)  # no DNA yet
    at.text_area(key="dna_text").input(SEQ).run(timeout=T)
    cells = _cells(at)
    assert '<span class="dt-td">1</span>' in cells and '<span class="dt-td">0</span>' in cells
    assert cut_counts(SEQ, False, ("XbaI", "SmaI")) == {"XbaI": 1, "SmaI": 0}
    assert cut_counts(SEQ, False, ("XbaI",))["XbaI"] == len(digest(SEQ, ["XbaI"], False).cut_sites)


def test_search_keeps_selection_and_row_checkbox_selects() -> None:
    at = open_module_01(APP, timeout=T)
    at.text_area(key="dna_text").input(SEQ).run(timeout=T)
    at.multiselect(key="enzymes").select("XbaI").run(timeout=T)
    assert at.checkbox(key=PICK_PREFIX + "XbaI").value is True
    at.text_input(key=SEARCH_KEY).input("sma").run(timeout=T)
    keys = {c.key for c in at.checkbox}
    assert PICK_PREFIX + "SmaI" in keys and PICK_PREFIX + "XbaI" not in keys  # table filtered ...
    assert at.multiselect(key="enzymes").value == ["XbaI"]                     # ... selection kept
    at.checkbox(key=PICK_PREFIX + "SmaI").check().run(timeout=T)
    assert not at.exception, [e.value for e in at.exception]
    assert at.multiselect(key="enzymes").value == ["XbaI", "SmaI"]
    at.text_input(key=SEARCH_KEY).input("").run(timeout=T)
    at.checkbox(key=PICK_PREFIX + "XbaI").uncheck().run(timeout=T)
    assert at.multiselect(key="enzymes").value == ["SmaI"]


def test_outside_catalog_enzyme_from_example_is_in_the_table() -> None:
    """arayuz-sade: an enzyme outside the 10-enzyme catalogue (VspI) is still selectable and kept in the table, but
    without the "(katalog dışı)" mark and the long note."""
    at = open_example(APP, "pbad24", timeout=300)
    at = goto(at, MODULE_DNA, timeout=T)
    assert not at.exception, [e.value for e in at.exception]
    vspi = at.checkbox(key=PICK_PREFIX + "VspI")
    assert vspi.value is True and vspi.label == "VspI"
    assert not any("katalog dışı" in c.value for c in at.caption)
    boxes = " ".join(h.proto.body for h in at.get("html") if "dt-sayi" in h.proto.body)
    assert "3406 bp" in boxes and "1136 bp" in boxes  # fragments under the enzyme card


def test_selections_survive_navigation_between_modules() -> None:
    at = open_example(APP, "pbad24", timeout=300)
    lanes = None
    for page in (MODULE_DNA, MODULE_GA, MODULE_GEL, MODULE_HOME, MODULE_GEL, MODULE_GA, MODULE_DNA):
        at = goto(at, page, timeout=T)
        assert not at.exception, (page, [e.value for e in at.exception])
        if page == MODULE_DNA:
            assert at.multiselect(key="enzymes").value == ["HindIII", "VspI"]
            assert at.radio(key="topology").value == "Halkasal"
        if page == MODULE_GEL:
            value = at.multiselect(key="gel_lanes").value
            assert value and (lanes is None or value == lanes)
            lanes = value


def test_fragment_bar_is_proportional_and_lists_every_fragment() -> None:
    bar = fragment_bar((3000, 1000, 40), (3000, 1000))
    assert bar.count('class="dt-seg"') == 3
    assert "flex:0.742574 " in bar and "flex:0.247525 " in bar  # 3000/4040, 1000/4040
    assert 'title="40 bp"' in bar and "#c9c2e3" in bar  # out-of-range fragment kept, shown pale


def test_band_rows_follow_the_computed_bands() -> None:
    cfg, _ = load_gel_settings()
    result = compute_gel([Lane("A", (3406, 1136), SOURCE_DIGEST), Lane("B", (50,), SOURCE_DIGEST)], None, cfg,
                         (100, 10000), "test")
    assert band_rows(result) == [("A", "3406"), ("", "1136"), ("B", "50 (ölçek dışı ▼)")]


def test_bp_axis_uses_the_same_model_and_footer_lines_do_not_overlap() -> None:
    cfg, _ = load_gel_settings()
    result = compute_gel([Lane("A", (3406, 1136), SOURCE_DIGEST)], None, cfg, (100, 10000), "test")
    ticks = scale_ticks(result.scale)
    assert ticks == [10000, 5000, 2000, 1000, 500, 200, 100]
    fig = draw_gel(result, GelVisual())
    texts = {t.get_text(): t for t in fig.axes[0].texts}
    for bp in ticks:  # each label sits at d = a − b·log10(bp)
        assert abs(texts[f"{bp:g}"].get_position()[1] - result.scale.distance(bp)) < 1e-9
    simulation = texts["SİMÜLASYON"]
    footer = next(t for s, t in texts.items() if s.startswith("d = a − b·log10(bp)"))
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    a, b = simulation.get_window_extent(renderer), footer.get_window_extent(renderer)
    plt.close(fig)
    assert not a.overlaps(b)
