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


def test_demo_ga_steps_with_ten_enzyme_catalog() -> None:
    """docs/DEMO.md steps 3, 4 and 10: GA on the demo DNA (seed 0, 10-enzyme catalogue), 03 from the sidebar, GA in 05."""
    at = AppTest.from_file(APP).run(timeout=60)
    at.button(key="load_demo").click().run(timeout=60)
    assert at.radio(key="dna_source").value == "bilinmiyor_sentetik"  # demo data: source unknown (synthetic)
    at.button(key="run_digest").click().run(timeout=60)
    at.sidebar.radio(key="nav_module").set_value(MODULES[1]).run(timeout=60)
    assert any("Kombinasyon uzayı: **175**" in m.value for m in at.info)
    at.button(key="run_ga").click().run(timeout=120)
    assert not at.exception, [e.value for e in at.exception]
    metrics = {m.label: m.value for m in at.metric}
    assert metrics["Önerilen kombinasyon (GA)"] == "XbaI + EcoRI" and metrics["Fitness"] == "0.9500"
    at.sidebar.radio(key="nav_module").set_value(MODULES[2]).run(timeout=60)  # 01 and GA lanes selected by default
    at.sidebar.radio(key="nav_module").set_value(MODULES[3]).run(timeout=60)
    at.button(key="gel4_syn_make").click().run(timeout=60)
    at.button(key="send_compare").click().run(timeout=60)
    assert list(at.selectbox(key="cmp_lane").options) == ["Şerit 2", "Şerit 3"]
    at.radio(key="cmp_source").set_value("GA önerisi: XbaI + EcoRI").run(timeout=60)
    metrics = {m.label: m.value for m in at.metric}
    # expected (GA) 250/157/993/600 vs observed lane 2 (01: 250/452/698/600): 2 matched, 2 missing, 2 extra
    assert [metrics[k] for k in ("Eşleşen (yeşil)", "Eksik (kırmızı)", "Fazla (turuncu)")] == ["2", "2", "2"]
    assert metrics["Uyum puanı (0–100)"] == "17.8" and metrics["Basit eşik puanı (ablasyon)"] == "0"
    # extra bands 452 and 698 lie between the expected 157 and 993 -> K1 (partial digest), shown with its source link
    expert = [i.value for i in at.info if "Olası açıklama" in i.value]
    k1 = next(v for v in expert if v.startswith("**[K1]"))
    assert "](https://www.neb.com/en/faqs/why-do-i-see-additional-dna-bands-on-my-gel-after-a-restriction-digest)" in k1
    # the HTML report carries the same explanations with clickable source links
    from digesttwin.compare.report import collect, to_html
    page = to_html(collect(analysis_id="t", record=None, circular=False, outcome=at.session_state["comparison_result"]))
    # demo DNA source "bilinmiyor (sentetik)": K4b only as a one-line low-priority note
    assert "[K1] Kısmi kesim" in page and "Not (K4b, düşük öncelik)" in page and "bilinmiyor (sentetik)" in page
    assert "[K4b]" not in page and "Pasif kurallar" not in page
    assert '<a href="https://www.neb.com/en/faqs/why-do-i-see-additional-dna-bands-on-my-gel-after-a-restriction-digest">' in page
    at.selectbox(key="cmp_lane").set_value("Şerit 3").run(timeout=60)
    assert {m.label: m.value for m in at.metric}["Uyum puanı (0–100)"] == "100.0"
