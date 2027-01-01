"""Exhibition demo data (synthetic) and app navigation (only modules 01–05)."""

from __future__ import annotations

from pathlib import Path

from streamlit.testing.v1 import AppTest

from digesttwin.demo import load_demo
from digesttwin.digest import digest
from scripts.make_demo import build
from tests.nav import (current_page, demo_text, enter_demo, fragment_lengths, goto, html_text, make_synthetic,
                       module_menu_pages, open_module_01)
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
    assert module_menu_pages(at) == MODULES and len(MODULES) == 5


def test_every_module_has_a_short_explanation_and_no_method_box() -> None:
    """arayuz-sade: under each module title one or two short sentences; the long method notes ("Bu modül ne yapar",
    "Yöntem notu") moved to the report."""
    at = AppTest.from_file(APP).run(timeout=30)
    for module in MODULES:
        goto(at, module, timeout=30)
        assert not at.exception, module
        assert not any("Bu modül ne yapar" in m.value for m in at.markdown), module
        assert not any(e.label.startswith("Yöntem notu") for e in at.expander), module


def test_demo_dna_pasted_in_module_01_gives_the_hand_computed_fragments() -> None:
    """arayuz-sade: the "Demo verisini yükle" button left Module 01; the same synthetic demo DNA pasted as text gives
    the same fragments."""
    at = open_module_01(APP, timeout=30)
    assert "load_demo" not in {b.key for b in at.button}
    enter_demo(at, timeout=30)
    assert not at.exception, [e.value for e in at.exception]
    assert at.multiselect(key="enzymes").value == ["XbaI", "SmaI"]
    at.button(key="run_digest").click().run(timeout=30)
    assert fragment_lengths(at) == [250, 452, 698, 600]  # arayuz-siyah: HTML fragment table
    assert demo_text().startswith(">")


def test_full_demo_flow_01_to_05() -> None:
    """The click sequence of docs/DEMO.md works end to end (synthetic data, test ladder)."""
    at = open_module_01(APP, timeout=60)
    enter_demo(at)  # arayuz-sade: pasted instead of the removed demo button
    at.button(key="run_digest").click().run(timeout=60)
    at.button(key="send_gel_tab1").click().run(timeout=60)
    assert current_page(at) == MODULES[2] and not at.exception
    goto(at, MODULES[3])
    make_synthetic(at)  # 03 lanes are used for the synthetic image (the removed screen generator)
    assert not at.exception and "✓ Kalibrasyon" in html_text(at)  # arayuz-siyah: status line beside the ladder
    at.button(key="send_compare").click().run(timeout=60)
    assert current_page(at) == MODULES[4] and not at.exception
    metrics = {m.label: m.value for m in at.metric}
    assert metrics["eşleşen"] == "4" and metrics["eksik"] == "0"


def test_demo_ga_steps_with_ten_enzyme_catalog() -> None:
    """docs/DEMO.md steps 3, 4 and 10: GA on the demo DNA (seed 0, 10-enzyme catalogue), 03 from the sidebar, GA in 05."""
    at = open_module_01(APP, timeout=60)
    enter_demo(at)  # arayuz-sade: pasted; the DNA source is fixed to "bilinmiyor" (no source choice on screen)
    at.button(key="run_digest").click().run(timeout=60)
    goto(at, MODULES[1])
    assert any("Kombinasyon uzayı: **175**" in m.value for m in at.caption)
    at.button(key="run_ga").click().run(timeout=120)
    assert not at.exception, [e.value for e in at.exception]
    metrics = {m.label: m.value for m in at.metric}
    assert metrics["Önerilen enzimler"] == "XbaI + EcoRI" and metrics["Uygunluk puanı (0–1)"] == "0,95"
    goto(at, MODULES[2])  # 01 and GA lanes selected by default
    goto(at, MODULES[3])
    make_synthetic(at)
    at.button(key="send_compare").click().run(timeout=60)
    assert list(at.selectbox(key="cmp_lane").options) == ["Şerit 2", "Şerit 3"]
    at.radio(key="cmp_source").set_value("XbaI + EcoRI (öneri)").run(timeout=60)  # arayuz-siyah: short source name
    metrics = {m.label: m.value for m in at.metric}
    # expected (GA) 250/157/993/600 vs observed lane 2 (01: 250/452/698/600): 2 matched, 2 missing, 2 extra
    assert [metrics[k] for k in ("eşleşen", "eksik", "fazla")] == ["2", "2", "2"]
    assert metrics["Uyum puanı (0–100)"] == "17,8"  # arayuz-siyah: decimal comma
    # arayuz-sade: the simple threshold score left the screen (score details are in the report); same value
    assert at.session_state["comparison_result"].simple_score == 0
    # extra bands 452 and 698 lie between the expected 157 and 993 -> K1 (partial digest), shown with its source link
    expert = [i.value for i in at.info if "Olası açıklama" in i.value]
    k1 = next(v for v in expert if v.startswith("**[K1]"))
    assert "](https://www.neb.com/en/faqs/why-do-i-see-additional-dna-bands-on-my-gel-after-a-restriction-digest)" in k1
    # the HTML report carries the same explanations with clickable source links
    from digesttwin.compare.report import collect, to_html
    page = to_html(collect(analysis_id="t", record=None, circular=False, outcome=at.session_state["comparison_result"]))
    # DNA source "bilinmiyor" (arayuz-sade: fixed, no source choice): K4b only as a one-line low-priority note
    # UI part 5: rule names in the explanations, codes under "Teknik ayrıntılar"
    assert "K1 — Kısmi kesim (açıklama)" in page and "Not (düşük öncelik, " in page and "DNA kaynağı (01): bilinmiyor" in page
    assert "K4b — " in page and "(düşük öncelikli not)" in page
    assert "[K4b]" not in page and "Pasif kurallar" not in page
    assert '<a href="https://www.neb.com/en/faqs/why-do-i-see-additional-dna-bands-on-my-gel-after-a-restriction-digest">' in page
    at.selectbox(key="cmp_lane").set_value("Şerit 3").run(timeout=60)
    assert {m.label: m.value for m in at.metric}["Uyum puanı (0–100)"] == "100"  # arayuz-siyah: whole score without ",0"
