"""Module 05 UI (AppTest): full 01 → 03 → 04 (synthetic gel) → 05 flow, invalidation, empty state."""

from __future__ import annotations

from pathlib import Path

from streamlit.testing.v1 import AppTest

from tests.nav import current_page, goto_index, make_synthetic, open_module_01
from ui.tab5 import SCREEN_SCORE_NOTE, score_text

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
    make_synthetic(at)  # synthetic gel from the Module 03 lanes (the removed screen button's generator)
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
    assert metrics["eşleşen"] == "3" and metrics["eksik"] == "0" and metrics["fazla"] == "0"
    assert float(metrics["Uyum puanı (0–100)"].replace(",", ".")) >= 85
    text = _text(at)
    assert SCREEN_SCORE_NOTE in text and "SENTETİK" in text  # arayuz-siyah: the short sentence asked for
    # rule base filled (DigestTwin team, 2026-12-08), K7/K8 active too: no "waiting" or "passive" note; perfect match fires no rule
    # UI part 5: no rule fired and no missing/extra band -> "Belirgin bir fark bulunmadı; açıklama gerekmiyor."
    assert "Kural tabanı bekleniyor" not in text and "Belirgin bir fark bulunmadı" in text and "Pasif" not in text
    # arayuz-sade: PDF (Edge, offline) and HTML; Markdown/JSON and the score details left the screen
    from ui.pdf_export import find_edge
    want = {"Raporu indir (HTML)"} | ({"Raporu indir (PDF)"} if find_edge() else set())
    assert {b.proto.label for b in at.get("download_button")} == want
    assert float(metrics["Uyum puanı (0–100)"].replace(",", ".")) > 95  # rescaled: near-perfect synthetic match
    assert "Kapsama:" not in text and "Ham ağırlık merkezi" not in text and not at.expander
    assert "cmp_tol" not in {n.key for n in at.number_input}  # tolerance fixed at ±10 %
    assert at.session_state["comparison_result"].tolerance_pct == 10
    assert [t.key for t in at.text_area] == ["cmp_notes"]
    # the details are in the report instead
    from digesttwin.compare.report import collect, to_html
    page = to_html(collect(analysis_id="t", real=at.session_state["realgel_result"],
                           outcome=at.session_state["comparison_result"]))
    assert "Kapsama:" in page and "Ham ağırlık merkezi" in page
    # same score as on screen (the screen writes "99,2" / "100", the report keeps its one-decimal form)
    score = at.session_state["comparison_result"].fuzzy.score
    assert f"Uyum puanı: {score:.1f} / 100" in page
    assert metrics["Uyum puanı (0–100)"] == score_text(score)


def test_changing_dna_removes_comparison() -> None:
    at = _full_flow()
    assert at.session_state["comparison_result"] is not None
    at = _goto(at, 0)
    at.text_area(key="dna_text").input(_seq() + "A").run(timeout=T)
    assert "comparison_result" not in at.session_state
    at = _goto(at, 4)
    assert not at.exception
    assert "Beklenen sonuç yok" in _text(at) and not any(m.label.startswith("Uyum") for m in at.metric)


def test_dna_source_is_fixed_unknown_and_still_part_of_the_fingerprint() -> None:
    """arayuz-sade: the DNA source choice left Module 01; the value is always "bilinmiyor". The comparison still
    keys its result on the source, so a different source would never reuse an old expert result."""
    from ui.tab5 import comparison_fingerprint

    at = _full_flow()
    old = at.session_state["comparison_result"]
    # arayuz-siyah: the "DNA kaynağı (01)" line left the screen (technical text); the report keeps it
    assert old.dna_source == "bilinmiyor" and "DNA kaynağı (01)" not in _text(at)
    at = _goto(at, 0)
    assert "dna_source" not in {r.key for r in at.radio}
    src = {"fp": "x"}
    fps = {comparison_fingerprint({"dna_source_value": value}, src, 1, 10.0) for value in ("bilinmiyor", "okaryotik")}
    assert len(fps) == 2


def test_new_photo_with_filled_notes_warns_and_clears_only_on_click() -> None:
    """arayuz-siyah: a new gel photo while the notes are filled shows a warning and a "Notu temizle" button; the
    notes are never deleted on their own."""
    from ui.tab5 import NOTES_STALE

    at = _full_flow()
    at.text_area(key="cmp_notes").input("Şerit 2 soluk").run(timeout=T)
    assert NOTES_STALE not in _text(at) and "cmp_notes_clear" not in {b.key for b in at.button}
    at = _goto(at, 3)
    make_synthetic(at, seed=2)  # another photo
    at = _goto(at, 4)
    assert not at.exception, [e.value for e in at.exception]
    assert NOTES_STALE in _text(at)
    assert at.text_area(key="cmp_notes").value == "Şerit 2 soluk"  # kept
    at.button(key="cmp_notes_clear").click().run(timeout=T)
    assert at.text_area(key="cmp_notes").value == ""
    assert NOTES_STALE not in _text(at) and "cmp_notes_clear" not in {b.key for b in at.button}
