"""End-to-end UI tests of Module 02 with Streamlit AppTest (synthetic DNA).

The app uses the project catalogue (currently XbaI and SmaI only), so the
space is 3 combinations; that is enough to exercise the whole screen.
"""

from __future__ import annotations

from pathlib import Path

from streamlit.testing.v1 import AppTest

from tests.nav import goto_index, open_module_01, screen_table

from ui.tab2 import block_reason

APP = str(Path(__file__).resolve().parents[1] / "app.py")
# Synthetic 40 bp: XbaI site (TCTAGA) at 5-10 and SmaI site (CCCGGG) at 25-30.
SEQ = "AAAATCTAGAAAAAAAAAAAAAAACCCGGGAAAAAAAAAA"


def _goto(at: AppTest, index: int) -> AppTest:
    return goto_index(at, index, timeout=60)


def _with_dna() -> AppTest:
    at = open_module_01(APP, timeout=60)
    at.text_area(key="dna_text").input(SEQ).run(timeout=60)
    return _goto(at, 1)


def _text(at: AppTest) -> str:
    return " ".join(m.value for m in (*at.markdown, *at.info, *at.caption, *at.warning, *at.success))


def test_without_dna_asks_for_module_01() -> None:
    at = _goto(AppTest.from_file(APP).run(timeout=60), 1)
    assert not at.exception
    assert "Önce DNA ve enzimler sayfasında bir DNA girin" in _text(at)  # arayuz-siyah: page name, not "01"


def test_optimisation_end_to_end_and_setting_change_removes_result() -> None:
    at = _with_dna()
    assert not at.exception, [e.value for e in at.exception]
    assert "Kombinasyon uzayı: **175**" in _text(at)  # arayuz-sade: the scale note ("tam arama ucuzdur") is in the report
    assert "Henüz hesaplanmadı" in _text(at)

    at.button(key="run_ga").click().run(timeout=60)
    assert not at.exception, [e.value for e in at.exception]
    # arayuz-sade: the method comparison left the screen (report); the score card and one search line stay
    assert not any("Yöntem" in df.value.columns for df in at.dataframe)
    assert screen_table(at, "ga_card")  # arayuz-siyah: score card and top 5 are HTML tables
    assert screen_table(at, "ga_top5")
    assert any("kombinasyonun" in c.value and "denenerek bulundu" in c.value for c in at.caption)
    assert "Henüz hesaplanmadı" not in _text(at)

    at.number_input(key="ga_seed").set_value(7).run(timeout=60)
    assert screen_table(at, "ga_card") is None
    assert "geçersiz sayıldı" in _text(at)


def test_k_change_also_invalidates() -> None:
    at = _with_dna()
    at.button(key="run_ga").click().run(timeout=60)
    assert screen_table(at, "ga_card") is not None
    at.number_input(key="ga_k").set_value(1).run(timeout=60)
    assert screen_table(at, "ga_card") is None


def test_apply_updates_module_01_selection_and_invalidates_its_result() -> None:
    at = open_module_01(APP, timeout=60)
    at.text_area(key="dna_text").input(SEQ).run(timeout=60)
    at.multiselect(key="enzymes").select("SmaI").run(timeout=60)
    at.button(key="run_digest").click().run(timeout=60)
    assert screen_table(at, "cuts") is not None

    at = _goto(at, 1)
    at.button(key="run_ga").click().run(timeout=60)
    best = at.metric[0].value
    at.button(key="apply_ga").click().run(timeout=60)
    assert "güncellendi" in _text(at)
    assert not at.button(key="send_gel").disabled  # Stage 3: lane can be sent to the gel

    at = _goto(at, 0)
    assert not at.exception
    assert at.multiselect(key="enzymes").value == best.split(" + ")
    assert "Henüz hesaplanmadı" in _text(at)  # old digest result no longer shown


def test_result_survives_navigation() -> None:
    at = _with_dna()
    at.number_input(key="ga_seed").set_value(3).run(timeout=60)
    at.button(key="run_ga").click().run(timeout=60)
    at = _goto(_goto(at, 0), 1)
    assert at.number_input(key="ga_seed").value == 3
    assert screen_table(at, "ga_card")  # score card still shown


def test_invalid_range_shows_error() -> None:
    at = _with_dna()
    at.number_input(key="ga_min_bp").set_value(20000.0).run(timeout=60)
    assert any("Ayarlar geçersiz" in e.value for e in at.error)


def test_lists_catalog_enzymes_that_do_not_cut() -> None:
    at = open_module_01(APP, timeout=60)
    at.text_area(key="dna_text").input("AAAATCTAGAAAAAAAAAAA").run(timeout=60)  # XbaI site only
    at = _goto(at, 1)
    warnings = [w.value for w in at.warning]
    assert any(w.startswith("Bu DNA'yı kesmiyor: SmaI") for w in warnings)
    assert not any("XbaI" in w and "kesmiyor" in w for w in warnings)


def test_block_reason() -> None:
    assert block_reason(0) and block_reason(1) and "en az 2" in block_reason(1)
    assert block_reason(2) is None
