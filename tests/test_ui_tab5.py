"""Module 05 UI (AppTest): full 01 → 03 → 04 (synthetic gel) → 05 flow, invalidation, empty state."""

from __future__ import annotations

from pathlib import Path

from streamlit.testing.v1 import AppTest

from tests.nav import current_page, goto_index, open_module_01

from digesttwin.compare.fuzzy import SCORE_NOTE

APP = str(Path(__file__).resolve().parents[1] / "app.py")
T = 60


def _seq() -> str:
    bases = ["A"] * 6000  # synthetic: XbaI sites -> 800 / 1500 / 3700 bp
    for pos in (800, 2300):
        bases[pos - 1:pos + 5] = list("TCTAGA")
    return "".join(bases)


def _goto(at: AppTest, index: int) -> AppTest:
    return goto_index(at, index, timeout=T)


def _text(at: AppTest) -> str:
    return " ".join(m.value for m in (*at.markdown, *at.info, *at.caption, *at.warning, *at.success, *at.error))


def _full_flow() -> AppTest:
    at = open_module_01(APP, timeout=T)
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
    assert current_page(at) == "05 Karşılaştırma ve Uzman Sistem"
    metrics = {m.label: m.value for m in at.metric}
    assert metrics["Eşleşen (yeşil)"] == "3" and metrics["Eksik (kırmızı)"] == "0" and metrics["Fazla (turuncu)"] == "0"
    assert float(metrics["Uyum puanı (0–100)"]) >= 85
    text = _text(at)
    assert SCORE_NOTE in text and "SENTETİK" in text
    # rule base filled (Merve, 2026-12-08), K7/K8 active too: no "waiting" or "passive" note; perfect match fires no rule
    # UI part 5: no rule fired and no missing/extra band -> "Belirgin bir fark bulunmadı; açıklama gerekmiyor."
    assert "Kural tabanı bekleniyor" not in text and "Belirgin bir fark bulunmadı" in text and "Pasif" not in text
    assert {b.proto.label for b in at.get("download_button")} == {"Raporu indir (HTML)", "Rapor (Markdown)", "Sonuç özeti (JSON)"}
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


def test_dna_source_in_01_feeds_and_invalidates_the_expert_result() -> None:
    at = _full_flow()
    old = at.session_state["comparison_result"]
    assert old.dna_source == "bilinmiyor" and "DNA kaynağı (01): bilinmiyor" in _text(at)
    at = _goto(at, 0)
    radio = at.radio(key="dna_source")
    assert list(radio.options) == ["bilinmiyor", "bakteri / plazmit / faj", "ökaryotik"] and radio.value == "bilinmiyor"
    radio.set_value("okaryotik").run(timeout=T)
    at = _goto(at, 4)
    assert not at.exception, [e.value for e in at.exception]
    new = at.session_state["comparison_result"]
    assert new is not old and new.dna_source == "okaryotik"  # recomputed for the new source, old result not reused
    assert "DNA kaynağı (01): ökaryotik" in _text(at) and new.summary()["dna_kaynagi"] == "ökaryotik"
