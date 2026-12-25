"""Sidebar menu, ✓ marks and start page (Streamlit AppTest, synthetic DNA)."""

from __future__ import annotations

from pathlib import Path

from streamlit.testing.v1 import AppTest

from tests.nav import current_page, goto, open_module_01
from ui.home import HERO_TITLE, NOTE
from ui.sidebar import MENU_LABELS, MODULE_DNA, MODULE_GEL, MODULE_HOME, PAGES

APP = str(Path(__file__).resolve().parents[1] / "app.py")
T = 60
SEQ = "AAAATCTAGAAAAA"
EXPECTED_LABELS = ["Başlangıç", "1 · DNA ve enzimler", "2 · Enzim kombinasyonu", "3 · Sanal jel",
                   "4 · Gerçek jel analizi", "5 · Karşılaştırma"]


def _menu(at: AppTest) -> list:
    return [at.sidebar.button(key=f"nav_btn_{i}") for i in range(len(PAGES))]


def _labels(at: AppTest) -> list[str]:
    return [b.label for b in _menu(at)]


def _html(at: AppTest) -> str:
    return " ".join(str(getattr(e, "proto", e)) for e in at.get("html"))


def _digest() -> AppTest:
    at = open_module_01(APP, timeout=T)
    at.text_area(key="dna_text").input(SEQ).run(timeout=T)
    at.multiselect(key="enzymes").select("XbaI").run(timeout=T)
    at.button(key="run_digest").click().run(timeout=T)
    return at


def test_app_opens_on_start_page_with_menu_in_order() -> None:
    at = AppTest.from_file(APP).run(timeout=T)
    assert not at.exception, [e.value for e in at.exception]
    assert current_page(at) == MODULE_HOME
    assert _labels(at) == EXPECTED_LABELS
    assert [MENU_LABELS[p] for p in PAGES] == EXPECTED_LABELS
    assert at.sidebar.button(key="reset_session").label == "Oturumu sıfırla"


def test_selected_menu_button_is_primary() -> None:
    at = AppTest.from_file(APP).run(timeout=T)
    assert [b.proto.type for b in _menu(at)] == ["primary"] + ["secondary"] * 5
    at = goto(at, MODULE_GEL, timeout=T)
    assert current_page(at) == MODULE_GEL
    assert [b.proto.type for b in _menu(at)] == ["secondary"] * 3 + ["primary"] + ["secondary"] * 2


def test_start_page_texts_and_start_button() -> None:
    at = AppTest.from_file(APP).run(timeout=T)
    html = _html(at)
    assert HERO_TITLE == "Deneyini planla, sonucu tahmin et, gerçek jelle doğrula" and HERO_TITLE in html
    assert NOTE == "Eğitim ve araştırma amaçlıdır; laboratuvar doğrulamasının yerini almaz." and NOTE in html
    at.button(key="home_start").click().run(timeout=T)
    assert not at.exception
    assert current_page(at) == MODULE_DNA
    assert at.title[0].value == MODULE_DNA


def test_start_button_keeps_existing_inputs_and_result() -> None:
    at = _digest()
    at = goto(at, MODULE_HOME, timeout=T)
    at.button(key="home_start").click().run(timeout=T)
    assert at.text_area(key="dna_text").value == SEQ
    assert at.multiselect(key="enzymes").value == ["XbaI"]
    assert len(at.dataframe) == 2
    assert _labels(at)[1].endswith("✓")


def test_check_marks_follow_valid_results() -> None:
    at = AppTest.from_file(APP).run(timeout=T)
    assert not any("✓" in label for label in _labels(at))
    at = _digest()
    labels = _labels(at)
    assert labels[1] == "1 · DNA ve enzimler  ✓" and not any("✓" in x for i, x in enumerate(labels) if i != 1)
    at = goto(at, MODULE_GEL, timeout=T)  # the 01 lane makes a virtual gel
    assert _labels(at)[3] == "3 · Sanal jel  ✓"
    at = goto(at, MODULE_DNA, timeout=T)
    at.text_area(key="dna_text").input(SEQ + "GG").run(timeout=T)  # DNA changed -> both results stale
    assert not any("✓" in label for label in _labels(at))


def test_reset_clears_marks_and_returns_to_start() -> None:
    at = _digest()
    at.sidebar.button(key="reset_session").click().run(timeout=T)
    assert not at.exception
    assert current_page(at) == MODULE_HOME
    assert not any("✓" in label for label in _labels(at))
