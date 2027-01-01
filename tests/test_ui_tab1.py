"""End-to-end UI tests of module 01 with Streamlit AppTest (synthetic DNA)."""

from __future__ import annotations

from pathlib import Path

from streamlit.testing.v1 import AppTest

from tests.nav import goto, html_text, open_module_01, screen_table
from ui.sidebar import MODULES

from digesttwin.models import CutSite
from ui.restriction_map import assign_label_levels, draw_linear_map
from ui.tab1 import COL_CUT_BETWEEN, COL_CUT_POSITION, CUT_DEFINITION, POSITION_NOTE, preview

APP = str(Path(__file__).resolve().parents[1] / "app.py")
# Synthetic: XbaI T^CTAGA at bases 5-10 -> cut after base 5 -> 5 + 9 = 14 bp.
SEQ = "AAAATCTAGAAAAA"


def _run_digest() -> AppTest:
    at = open_module_01(APP, timeout=30)
    at.text_area(key="dna_text").input(SEQ).run(timeout=30)
    at.multiselect(key="enzymes").select("XbaI").run(timeout=30)
    at.button(key="run_digest").click().run(timeout=30)
    return at


def _markdown(at: AppTest) -> str:
    return " ".join(m.value for m in at.markdown)


def test_text_input_digest_shows_tables() -> None:
    at = _run_digest()
    assert not at.exception, [e.value for e in at.exception]
    # arayuz-siyah: screen tables are HTML (enzyme, position i); the user's own input carries no data label
    assert screen_table(at, "cuts") == [["XbaI", "5"]]
    assert screen_table(at, "fragments") == [["1 → 5", "5 bp"], ["6 → 14", "9 bp"]]
    assert "toplam tutuyor" in html_text(at)  # total check passed
    assert "Henüz hesaplanmadı" not in _markdown(at)


def test_cut_column_is_last_base_before_cut_not_search_value() -> None:
    # aaTCTAGAaaaa (12 bp): TCTAGA at bases 3-8, XbaI T^CTAGA cuts between base 3 and 4.
    # Table shows i = 3 (last base before the cut); Bio.Restriction search() returns 4.
    at = open_module_01(APP, timeout=30)
    at.text_area(key="dna_text").input("aaTCTAGAaaaa").run(timeout=30)
    at.multiselect(key="enzymes").select("XbaI").run(timeout=30)
    at.button(key="run_digest").click().run(timeout=30)
    assert not at.exception
    assert screen_table(at, "cuts") == [["XbaI", "3"]]  # i = 3, not search()'s 4
    assert screen_table(at, "fragments") == [["1 → 3", "3 bp"], ["4 → 12", "9 bp"]]
    assert any(c.value == POSITION_NOTE for c in at.caption)  # short definition under the table
    from digesttwin.digest import digest
    from ui.tab1 import _cut_table

    cuts = _cut_table(digest("aaTCTAGAaaaa".upper(), ["XbaI"], circular=False))  # report / CSV table
    assert list(cuts.columns) == ["No", "Kesimden önceki son baz (1 tabanlı)", "Kesim (bazlar arası)", "Enzim(ler)"]
    assert list(cuts[COL_CUT_BETWEEN]) == ["3 | 4"]
    assert "Kesim, üst iplikte i. ve i+1. baz arasındadır" in CUT_DEFINITION


def test_cut_csv_uses_same_column_names() -> None:
    from digesttwin.digest import digest
    from ui.tab1 import _cut_table

    csv_text = _cut_table(digest("AATCTAGAAAAA", ["XbaI"], circular=False)).to_csv(index=False)
    header, row = csv_text.splitlines()[:2]
    assert header == "No,Kesimden önceki son baz (1 tabanlı),Kesim (bazlar arası),Enzim(ler)"
    assert row == "1,3,3 | 4,XbaI"


def test_circular_origin_junction_shown_as_n_to_1() -> None:
    from digesttwin.digest import digest
    from ui.tab1 import _cut_table

    table = _cut_table(digest("AATTCAAAAG", ["EcoRI"], circular=True))  # cut between base 10 and base 1
    assert list(table[COL_CUT_POSITION]) == [10]
    assert list(table[COL_CUT_BETWEEN]) == ["10 | 1"]


def test_changing_dna_removes_old_result() -> None:
    at = _run_digest()
    assert screen_table(at, "cuts") is not None
    at.text_area(key="dna_text").input("AAAATCTAGAAAAATCTAGA").run(timeout=30)
    assert not at.exception
    assert screen_table(at, "cuts") is None
    assert "Henüz hesaplanmadı" in _markdown(at)
    assert any("geçersiz" in i.value for i in at.info)


def test_changing_topology_and_enzymes_removes_old_result() -> None:
    at = _run_digest()
    at.radio(key="topology").set_value("Halkasal").run(timeout=30)
    assert screen_table(at, "cuts") is None
    at = _run_digest()
    at.multiselect(key="enzymes").select("SmaI").run(timeout=30)
    assert screen_table(at, "cuts") is None


def test_invalid_dna_shows_turkish_error_and_disables_button() -> None:
    at = open_module_01(APP, timeout=30)
    at.text_area(key="dna_text").input("ACGNT").run(timeout=30)
    assert any("Geçersiz karakter 'N' (konum 4)" in e.value for e in at.error)
    assert at.button(key="run_digest").disabled


def test_inputs_and_result_survive_navigation() -> None:
    # Streamlit drops state of widgets that are not drawn; Module 01 must restore them.
    at = open_module_01(APP, timeout=30)
    at.text_area(key="dna_text").input(SEQ).run(timeout=30)
    at.radio(key="topology").set_value("Halkasal").run(timeout=30)
    at.multiselect(key="enzymes").select("XbaI").run(timeout=30)
    at.button(key="run_digest").click().run(timeout=30)
    other, dna = MODULES[1], MODULES[0]

    goto(at, other, timeout=30)
    assert at.session_state["dna_record"].sequence == SEQ  # shared with other modules
    assert at.session_state["dna_circular"] is True

    goto(at, dna, timeout=30)
    assert not at.exception
    assert at.text_area(key="dna_text").value == SEQ
    assert at.radio(key="topology").value == "Halkasal"
    assert at.multiselect(key="enzymes").value == ["XbaI"]
    assert screen_table(at, "cuts") is not None  # result still valid, not invalidated
    assert not any("geçersiz" in i.value for i in at.info)


def test_reset_session_clears_result() -> None:
    at = _run_digest()
    at.button(key="reset_session").click().run(timeout=30)
    at = goto(at, MODULES[0], timeout=30)  # reset returns to the start page
    assert screen_table(at, "cuts") is None
    assert at.text_area(key="dna_text").value == ""


def test_preview_shortens_long_sequence() -> None:
    long_seq = "A" * 30 + "C" * 1000 + "G" * 30
    shown = preview(long_seq)
    assert shown.startswith("A" * 30) and "G" * 30 in shown and "1.060 bp" in shown
    assert "C" * 31 not in shown
    assert preview("ACGT") == "ACGT"


def test_label_levels_do_not_overlap() -> None:
    positions, widths = [10, 12, 14, 100], [5, 5, 5, 5]
    levels = assign_label_levels(positions, widths, gap=0.5)
    assert levels == [0, 1, 2, 0]
    for row in set(levels):
        spans = sorted((p - w / 2, p + w / 2) for p, w, lv in zip(positions, widths, levels) if lv == row)
        assert all(a[1] < b[0] for a, b in zip(spans, spans[1:]))


def test_map_draws_with_many_cuts() -> None:
    sites = [CutSite(p, ("EcoRI",)) for p in range(10, 1000, 10)]  # 99 cuts -> labels go to table
    fig = draw_linear_map(1000, sites)
    assert "etiketler tabloda" in fig.axes[0].get_xlabel()
