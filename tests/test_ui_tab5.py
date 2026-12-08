"""Module 05 UI (AppTest): full 01 → 03 → 04 (synthetic gel) → 05 flow, invalidation, empty state."""

from __future__ import annotations

from pathlib import Path

from streamlit.testing.v1 import AppTest

from digesttwin.compare.fuzzy import SCORE_NOTE

APP = str(Path(__file__).resolve().parents[1] / "app.py")
T = 60


def _seq() -> str:
    bases = ["A"] * 6000  # synthetic: XbaI sites -> 800 / 1500 / 3700 bp
    for pos in (800, 2300):
        bases[pos - 1:pos + 5] = list("TCTAGA")
    return "".join(bases)


def _goto(at: AppTest, index: int) -> AppTest:
    nav = at.sidebar.radio(key="nav_module")
    return nav.set_value(nav.options[index]).run(timeout=T)


def _text(at: AppTest) -> str:
    return " ".join(m.value for m in (*at.markdown, *at.info, *at.caption, *at.warning, *at.success, *at.error))


def _full_flow() -> AppTest:
    at = AppTest.from_file(APP).run(timeout=T)
    at.text_area(key="dna_text").input(_seq()).run(timeout=T)
    at.multiselect(key="enzymes").select("XbaI").run(timeout=T)
    at.button(key="run_digest").click().run(timeout=T)
    at.button(key="send_gel_tab1").click().run(timeout=T)  # -> 03
    at = _goto(at, 3)
    at.button(key="gel4_syn_make").click().run(timeout=T)  # synthetic gel from the Module 03 lanes
    at.button(key="send_compare").click().run(timeout=T)  # -> 05
    return at


def test_empty_state() -> None:
    at = _goto(AppTest.from_file(APP).run(timeout=T), 4)
    assert not at.exception, [e.value for e in at.exception]
    assert SCORE_NOTE in _text(at) and "Henüz hesaplanmadı" in _text(at)


def test_full_flow_and_report() -> None:
    at = _full_flow()
    assert not at.exception, [e.value for e in at.exception]
    assert at.sidebar.radio(key="nav_module").value == "05 Karşılaştırma ve Uzman Sistem"
    metrics = {m.label: m.value for m in at.metric}
    assert metrics["Eşleşen (yeşil)"] == "3" and metrics["Eksik (kırmızı)"] == "0" and metrics["Fazla (turuncu)"] == "0"
    assert float(metrics["Uyum puanı (0–100)"]) >= 85
    text = _text(at)
    assert SCORE_NOTE in text and "SENTETİK" in text
    # rule base filled (Merve, 2026-12-08): no "waiting" message; perfect match fires no rule; K7/K8 passive note stays
    assert "Kural tabanı bekleniyor" not in text and "Hiçbir kural tetiklenmedi" in text
    assert "Pasif 2 kural" in text and "K7" in text and "K8" in text
    assert {b.proto.label for b in at.get("download_button")} == {"Rapor (HTML)", "Rapor (Markdown)", "Sonuç özeti (JSON)"}
    assert float(metrics["Uyum puanı (0–100)"]) > 95  # rescaled: near-perfect synthetic match
    assert "Kapsama:" in text and "Ham ağırlık merkezi" in text


def test_changing_dna_removes_comparison() -> None:
    at = _full_flow()
    assert at.session_state["comparison_result"] is not None
    at = _goto(at, 0)
    at.text_area(key="dna_text").input(_seq() + "A").run(timeout=T)
    assert "comparison_result" not in at.session_state
    at = _goto(at, 4)
    assert not at.exception
    assert "Beklenen sonuç yok" in _text(at) and not any(m.label.startswith("Uyum") for m in at.metric)
