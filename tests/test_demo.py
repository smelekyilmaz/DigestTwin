"""Exhibition demo data (synthetic) and app navigation (only modules 01–05)."""

from __future__ import annotations

from pathlib import Path

from streamlit.testing.v1 import AppTest

from digesttwin.demo import load_demo
from digesttwin.digest import digest
from scripts.make_demo import build
from ui.sidebar import MODULES

APP = str(Path(__file__).resolve().parents[1] / "app.py")


def test_demo_file_is_synthetic_and_reproducible() -> None:
    demo = load_demo()
    assert demo.record.source_label == "sentetik" and len(demo.record.sequence) == 2000
    assert demo.record.sequence == build(0)  # committed file == seeded generator
    assert demo.enzymes == ["XbaI", "SmaI"] and not demo.circular


def test_demo_sites_at_known_positions() -> None:
    seq = load_demo().record.sequence
    # hand-computed: TCTAGA starts at 250 and 1400, CCCGGG at 700 (1-based), no other site
    assert [i + 1 for i in range(len(seq)) if seq.startswith("TCTAGA", i)] == [250, 1400]
    assert [i + 1 for i in range(len(seq)) if seq.startswith("CCCGGG", i)] == [700]


def test_demo_fragments_match_hand_computation() -> None:
    demo = load_demo()
    for key, enzymes in (("XbaI", ["XbaI"]), ("SmaI", ["SmaI"]), ("XbaI+SmaI", ["XbaI", "SmaI"])):
        result = digest(demo.record.sequence, enzymes, False)
        assert result.fragment_lengths == demo.expected[key]
        assert sum(result.fragment_lengths) == 2000
    assert [c.position for c in digest(demo.record.sequence, ["XbaI", "SmaI"], False).cut_sites] == [250, 702, 1400]


def test_sidebar_has_only_the_five_modules() -> None:
    at = AppTest.from_file(APP).run(timeout=30)
    assert not at.exception
    assert list(at.sidebar.radio(key="nav_module").options) == MODULES and len(MODULES) == 5


def test_every_module_explains_itself() -> None:
    at = AppTest.from_file(APP).run(timeout=30)
    for module in MODULES:
        at.sidebar.radio(key="nav_module").set_value(module).run(timeout=30)
        assert not at.exception, module
        assert any("Bu modül ne yapar" in m.value for m in at.markdown), module


def test_load_demo_button_fills_module_01() -> None:
    at = AppTest.from_file(APP).run(timeout=30)
    at.button(key="load_demo").click().run(timeout=30)
    assert not at.exception, [e.value for e in at.exception]
    assert at.radio(key="input_mode").value == "Demo verisi (sentetik)"
    assert at.multiselect(key="enzymes").value == ["XbaI", "SmaI"]
    at.button(key="run_digest").click().run(timeout=30)
    text = " ".join(m.value for m in at.markdown)
    assert "sentetik" in text
    assert list(at.dataframe[1].value["Uzunluk (bp)"]) == [250, 452, 698, 600]


def test_full_demo_flow_01_to_05() -> None:
    """The click sequence of docs/DEMO.md works end to end (synthetic data, test ladder)."""
    at = AppTest.from_file(APP).run(timeout=60)
    at.button(key="load_demo").click().run(timeout=60)
    at.button(key="run_digest").click().run(timeout=60)
    at.button(key="send_gel_tab1").click().run(timeout=60)
    assert at.sidebar.radio(key="nav_module").value == MODULES[2] and not at.exception
    at.sidebar.radio(key="nav_module").set_value(MODULES[3]).run(timeout=60)
    assert at.checkbox(key="gel4_syn_use03").value  # 03 lanes are used for the synthetic image
    at.button(key="gel4_syn_make").click().run(timeout=60)
    assert not at.exception and any("Kalibrasyon" in s.value for s in at.success)
    at.button(key="send_compare").click().run(timeout=60)
    assert at.sidebar.radio(key="nav_module").value == MODULES[4] and not at.exception
    metrics = {m.label: m.value for m in at.metric}
    assert metrics["Eşleşen (yeşil)"] == "4" and metrics["Eksik (kırmızı)"] == "0"
