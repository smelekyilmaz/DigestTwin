"""End-to-end UI tests of Module 03 (virtual gel) with Streamlit AppTest (synthetic DNA)."""

from __future__ import annotations

from pathlib import Path

from streamlit.testing.v1 import AppTest

from tests.nav import current_page, goto_index, html_text, open_module_01

from digesttwin.gel.virtual_gel import LIMITATION_NOTE
from ui.tab3 import SCREEN_NOTE, order_lanes

APP = str(Path(__file__).resolve().parents[1] / "app.py")
# Synthetic 40 bp: XbaI site (TCTAGA) at 5-10 and SmaI site (CCCGGG) at 25-30.
SEQ = "AAAATCTAGAAAAAAAAAAAAAAACCCGGGAAAAAAAAAA"
T = 60


def _goto(at: AppTest, index: int) -> AppTest:
    return goto_index(at, index, timeout=T)


def _text(at: AppTest) -> str:
    return " ".join(m.value for m in (*at.markdown, *at.info, *at.caption, *at.warning, *at.success))


def _digest(enzyme: str = "XbaI") -> AppTest:
    at = open_module_01(APP, timeout=T)
    at.text_area(key="dna_text").input(SEQ).run(timeout=T)
    at.multiselect(key="enzymes").select(enzyme).run(timeout=T)
    at.button(key="run_digest").click().run(timeout=T)
    return at


def _gel_table(at: AppTest):
    """The sample lanes of the gel's fragment / migration table (the table is in the report, so the tests read the
    stored Module 03 result: GelResult.table()). arayuz-siyah: a ladder is chosen by default, so its rows are left
    out here; None when no sample lane is on the gel."""
    result = at.session_state["gel_result"] if "gel_result" in at.session_state else None
    if result is None:
        return None
    table = result.table()
    table = table[table["Kaynak"] != "merdiven"].reset_index(drop=True)
    return None if table.empty else table


def test_empty_gel_screen() -> None:
    at = _goto(AppTest.from_file(APP).run(timeout=T), 2)
    assert not at.exception, [e.value for e in at.exception]
    # 2027-01-02: the screen shows the short model note; the long LIMITATION_NOTE stays in the report
    assert any(w.value == SCREEN_NOTE for w in at.warning)
    # config/ladders.yaml holds two sourced ladders (NEB N0550, Thermo 10787018; 2026-12-08)
    options = at.selectbox(key="gel_ladder").options
    assert any("N0550" in o for o in options) and any("10787018" in o for o in options)
    assert "Merdiven verisi bekleniyor (ekip)" not in _text(at)
    assert at.selectbox(key="gel_ladder").value == options[1]  # arayuz-siyah: a ladder is chosen by default
    assert "Şerit yok" in _text(at)


def test_module_01_digest_appears_as_lane_with_downloads() -> None:
    at = _goto(_digest(), 2)
    assert not at.exception, [e.value for e in at.exception]
    table = _gel_table(at)
    assert sorted(table["Parça (bp)"]) == [5, 35]
    # visible range 100-10000 bp (fitness.yaml base value): both synthetic fragments are below it
    assert set(table["Aralık"]) == {"aralık dışı — küçük (alt kenar)"}
    assert table["Göç mesafesi (göreli)"].isna().all()
    # only the gel PNG download stays; arayuz-siyah: the gel is drawn as HTML (bands at the model distances)
    assert [b.proto.label for b in at.get("download_button")] == ["Jel görüntüsünü indir"]
    assert 'class="dt-gel"' in html_text(at) and "SİMÜLASYON" in html_text(at) and not at.expander
    assert at.button(key="gel_rerun")
    # 2027-01-02: the screen shows the short model note; the long LIMITATION_NOTE stays in the report
    assert any(w.value == SCREEN_NOTE for w in at.warning)


def test_module_01_button_sends_lane_and_switches_to_gel() -> None:
    at = _digest()
    at.button(key="send_gel_tab1").click().run(timeout=T)
    assert not at.exception, [e.value for e in at.exception]
    assert current_page(at) == "03 Sanal Jel"
    assert sorted(_gel_table(at)["Parça (bp)"]) == [5, 35]


def test_changing_dna_in_module_01_removes_lane() -> None:
    at = _goto(_digest(), 2)
    assert len(at.multiselect(key="gel_lanes").value) == 1
    at = _goto(at, 0)
    at.text_area(key="dna_text").input(SEQ + "A").run(timeout=T)
    at = _goto(at, 2)
    assert not at.exception, [e.value for e in at.exception]
    assert _gel_table(at) is None
    assert "Şerit yok" in _text(at)


def test_ga_send_to_gel_adds_ga_lane() -> None:
    at = open_module_01(APP, timeout=T)
    at.text_area(key="dna_text").input(SEQ).run(timeout=T)
    at = _goto(at, 1)
    at.button(key="run_ga").click().run(timeout=T)
    at.button(key="send_gel").click().run(timeout=T)
    assert not at.exception, [e.value for e in at.exception]
    assert current_page(at) == "03 Sanal Jel"
    table = _gel_table(at)
    assert set(table["Kaynak"]) == {"GA önerisi"}

    # GA result becomes invalid when the DNA changes in Module 01 -> lane disappears
    at = _goto(at, 0)
    at.radio(key="topology").set_value("Halkasal").run(timeout=T)
    at = _goto(at, 2)
    assert _gel_table(at) is None


def test_view_settings_and_lane_order_are_not_on_the_simplified_screen() -> None:
    """arayuz-sade: lane order and names and the view settings left the screen; the gel uses the config defaults
    and the selection order, and a rerun gives the same table."""
    at = _goto(_digest(), 2)
    before = _gel_table(at).copy()
    assert "gel_brightness" not in {s.key for s in at.slider} and "gel_labels" not in {c.key for c in at.checkbox}
    at.run(timeout=T)
    assert not at.exception
    assert _gel_table(at).equals(before)


def test_order_lanes() -> None:
    meta = {"b": {"Sıra": 1}, "a": {"Sıra": 2}}
    assert order_lanes(["a", "b", "c"], meta) == ["b", "a", "c"]  # c keeps its default 3
    assert order_lanes(["a", "b"], {"a": {"Sıra": 1}, "b": {"Sıra": 1}}) == ["a", "b"]  # tie: selection order
