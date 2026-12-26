"""Example experiments on the start page (UI part 5) and the small Module 04/05 and report changes of that part."""

from __future__ import annotations

from pathlib import Path

import pytest
from streamlit.testing.v1 import AppTest

from digesttwin.compare.report import NO_DIFFERENCE, TECHNICAL, collect, section_titles, to_html, to_markdown
from tests.nav import current_page, goto, open_module_01
from ui import examples
from ui.examples import EXAMPLE_MATCH, EXAMPLE_PARTIAL, EXAMPLE_REAL, PARTIAL_EXTRA_BP
from ui.session import (COMPARISON_FINGERPRINT, DIGEST_FINGERPRINT, GA_FINGERPRINT, GEL_FINGERPRINT, REALGEL_FINGERPRINT,
                        REALGEL_MASK)
from ui.sidebar import MODULE_COMPARE, MODULE_HOME, MODULE_REALGEL, MODULES

APP = str(Path(__file__).resolve().parents[1] / "app.py")
T = 120
FPS = (DIGEST_FINGERPRINT, GA_FINGERPRINT, GEL_FINGERPRINT, REALGEL_FINGERPRINT, COMPARISON_FINGERPRINT)


def _start() -> AppTest:
    return AppTest.from_file(APP).run(timeout=T)


def _metrics(at: AppTest) -> dict[str, str]:
    return {m.label: m.value for m in at.metric}


def _run_example(key: str) -> AppTest:
    at = _start()
    at.button(key=f"home_ex_{key}").click().run(timeout=T)
    assert not at.exception, [e.value for e in at.exception]
    return at


def test_start_page_shows_the_example_buttons() -> None:
    at = _start()
    keys = {b.key for b in at.button}
    expected = {"home_ex_uyumlu", "home_ex_sorunlu"} | ({"home_ex_gercek"} if examples.real_gel_available() else set())
    assert expected <= keys
    labels = {b.label for b in at.button}
    assert {"Uyumlu örnek (sentetik)", "Sorunlu örnek (sentetik)"} <= labels
    assert "ÖRNEK DENEYLER" in " ".join(h.proto.body for h in at.get("html"))


def test_real_gel_button_hidden_without_the_file(monkeypatch) -> None:
    monkeypatch.setattr(examples, "REAL_GEL", Path("yok") / "1_Thermo.tif")
    at = _start()
    assert "home_ex_gercek" not in {b.key for b in at.button}
    assert [e.key for e in examples.available_examples()] == [EXAMPLE_MATCH, EXAMPLE_PARTIAL]


def test_match_example_computes_every_step_and_opens_module_05() -> None:
    at = _run_example(EXAMPLE_MATCH)
    assert current_page(at) == MODULE_COMPARE
    for key in FPS:  # every step has a result of its own in the session
        assert at.session_state[key], key
    m = _metrics(at)
    assert [m["Eşleşen (yeşil)"], m["Eksik (kırmızı)"], m["Fazla (turuncu)"]] == ["4", "0", "0"]
    assert NO_DIFFERENCE in [s.value for s in at.success]  # no rule fired, no missing or extra band
    assert any("Örnek deney — Uyumlu örnek (sentetik)" in i.value for i in at.info)
    # opening every module afterwards recomputes nothing different: the example used the screens' defaults
    before = {k: at.session_state[k] for k in FPS}
    for page in MODULES:
        goto(at, page, timeout=T)
        assert not at.exception, (page, [e.value for e in at.exception])
    assert {k: at.session_state[k] for k in FPS} == before


def test_partial_example_shows_the_extra_band_and_whatever_score_results() -> None:
    at = _run_example(EXAMPLE_PARTIAL)
    assert current_page(at) == MODULE_COMPARE
    m = _metrics(at)
    assert [m["Eşleşen (yeşil)"], m["Eksik (kırmızı)"], m["Fazla (turuncu)"]] == ["4", "0", "1"]
    outcome = at.session_state["comparison_result"]
    extra = [o.bp for o in outcome.match.extra]
    assert len(extra) == 1 and abs(extra[0] - PARTIAL_EXTRA_BP) / PARTIAL_EXTRA_BP < 0.1
    assert float(m["Uyum puanı (0–100)"]) == pytest.approx(outcome.fuzzy.score, abs=0.05)  # shown as computed
    assert NO_DIFFERENCE not in [s.value for s in at.success]  # an extra band: the expert section keeps its text
    assert any("kısmi kesim" in i.value for i in at.info)
    assert at.session_state[REALGEL_MASK]["fp"] == at.session_state[REALGEL_FINGERPRINT]  # report draws the mask


def test_example_asks_before_deleting_session_data() -> None:
    at = open_module_01(APP, timeout=T)
    at.button(key="load_demo").click().run(timeout=T)
    at.button(key="run_digest").click().run(timeout=T)
    goto(at, MODULE_HOME, timeout=T)
    digest_fp = at.session_state[DIGEST_FINGERPRINT]
    at.button(key="home_ex_sorunlu").click().run(timeout=T)
    assert current_page(at) == MODULE_HOME and at.session_state[DIGEST_FINGERPRINT] == digest_fp  # nothing deleted yet
    assert any("Oturumda veri var" in w.value for w in at.warning)
    at.button(key="home_ex_cancel").click().run(timeout=T)
    assert not any("Oturumda veri var" in w.value for w in at.warning) and current_page(at) == MODULE_HOME
    at.button(key="home_ex_sorunlu").click().run(timeout=T)
    at.button(key="home_ex_confirm").click().run(timeout=T)
    assert not at.exception, [e.value for e in at.exception]
    assert current_page(at) == MODULE_COMPARE and _metrics(at)["Fazla (turuncu)"] == "1"


@pytest.mark.skipif(not examples.real_gel_available(), reason="1_Thermo.tif bu bilgisayarda yok (GelGenie verisi, depoda değil)")
def test_real_gel_example_opens_module_04_with_its_source() -> None:
    at = _run_example(EXAMPLE_REAL)
    assert current_page(at) == MODULE_REALGEL
    m = _metrics(at)
    assert m["Şerit sayısı"] == "12" and m["Bant sayısı"] == "218"
    note = next(i.value for i in at.info if "Gerçek jel örneği" in i.value)
    assert "CC BY 4.0" in note and "10.5281/zenodo.14641949" in note and "test bölümündeki" in note


def test_synthetic_gel_uses_the_module_01_digest_when_03_has_no_lanes() -> None:
    from digesttwin.demo import load_demo
    from digesttwin.digest import digest
    from ui.session import DNA_CIRCULAR, DNA_RECORD, TAB1_ENZYMES, digest_fingerprint, store_digest
    from ui.tab4 import synthetic_lanes

    demo = load_demo()
    state: dict = {DNA_RECORD: demo.record, DNA_CIRCULAR: False, TAB1_ENZYMES: ["XbaI", "SmaI"]}
    assert synthetic_lanes(state) == ([], False)
    store_digest(state, digest(demo.record.sequence, ["XbaI", "SmaI"], False),
                 digest_fingerprint(demo.record.sequence, False, ["XbaI", "SmaI"]))
    lanes, from_01 = synthetic_lanes(state)
    assert from_01 and [lane.fragments for lane in lanes] == [(250, 452, 698, 600)]


def test_module_04_sections_and_tall_gel_width() -> None:
    from ui.tab4 import MAX_GEL_HEIGHT_PX, display_width

    assert display_width((500, 1000)) == "stretch"
    assert display_width((1000, 500)) == int(MAX_GEL_HEIGHT_PX * 500 / 1000)  # 2:1 gel -> 380 px wide
    at = _run_example(EXAMPLE_MATCH)
    goto(at, MODULE_REALGEL, timeout=T)
    labels = [e.label for e in at.expander]
    assert "Kalibrasyon grafiği" in labels and any(lab.startswith("Etikete göre başarı") for lab in labels)
    assert "Precision" in _metrics(at)


def test_score_bar_marker_and_no_delta_arrow() -> None:
    from ui.tab5 import _score_bar

    bar = _score_bar(74.0)
    assert 'class="dt-scorebar-marker" style="left:74.0%"' in bar and ">74.0<" in bar
    at = _run_example(EXAMPLE_MATCH)
    score = next(m for m in at.metric if m.label == "Uyum puanı (0–100)")
    assert not score.proto.delta  # category is plain text, no metric arrow
    assert any(md.value.startswith("**Değerlendirme:**") for md in at.markdown)


def test_report_summary_turkish_names_and_technical_section_last() -> None:
    at = _run_example(EXAMPLE_PARTIAL)
    outcome = at.session_state["comparison_result"]
    report = collect(analysis_id="t", record=at.session_state["dna_record"], circular=False,
                     digest=at.session_state["digest_result"], real=at.session_state["realgel_result"], outcome=outcome,
                     technical={"fuzzy.yaml kaynağı": "x"})
    page = to_html(report)
    assert section_titles(report)[-1] == TECHNICAL
    assert page.index('<div class="summary"><h2>Özet</h2>') < page.index("<h2>Analiz kimliği ve tarihi</h2>")
    assert f"{outcome.fuzzy.score:.1f} / 100 — {outcome.fuzzy.category}" in page
    assert "4 eşleşen, 0 eksik, 1 fazla" in page and "ornek_dna_2000bp (2000 bp, doğrusal)" in page
    for code in ("cok_iyi", "zayif", "dusuk", "yuksek"):
        assert code not in page, code
    tech = page[page.index(TECHNICAL):]
    assert "Ham ağırlık merkezi" in tech and "fuzzy.yaml kaynağı: x" in tech and "config/fitness.yaml" in tech
    assert "Uzman sistem kural kodları" in tech
    assert "Ham ağırlık merkezi" not in page[:page.index(TECHNICAL)]
    assert "## Özet" in to_markdown(report)


def test_report_no_difference_message_only_without_rules_and_band_differences() -> None:
    at = _run_example(EXAMPLE_MATCH)
    page = to_html(collect(analysis_id="t", outcome=at.session_state["comparison_result"]))
    assert NO_DIFFERENCE in page and "Hiçbir kural tetiklenmedi" not in page


def test_partial_example_shows_k1_first_then_k3() -> None:
    """K1 adjacent-sum condition (2026-12-26): 1 301 bp ≈ 698 + 600 -> K1 first, K3 as the lower-probability one."""
    at = _run_example(EXAMPLE_PARTIAL)
    ex = at.session_state["comparison_result"].expert
    assert [(f.rule.id, f.level) for f in ex.explanations] == [("K1", "olası açıklama"), ("K3", "daha düşük olasılık")]
    assert "698 + 600 = 1 298 bp" in ex.explanations[0].evidence
    shown = [i.value for i in at.info if "Olası açıklama" in i.value]
    assert shown[0].startswith("**[K1]") and shown[1].startswith("**[K3]")


def test_matching_table_screen_copy_with_extra_and_missing_bands() -> None:
    """Screen only: integers for bp, "—" for empty cells; the stored table (report, downloads) is unchanged."""
    import pandas as pd

    from ui.tab5 import screen_matching_table

    table = pd.DataFrame([
        {"Durum": "eşleşti", "Beklenen bp": 698.0, "Beklenen parçalar": "698", "Gözlenen bp": 700, "Gözlenen bant no": 2,
         "% hata": 0.28, "Not": ""},
        {"Durum": "eksik", "Beklenen bp": 452.0, "Beklenen parçalar": "452", "Gözlenen bp": None, "Gözlenen bant no": None,
         "% hata": None, "Not": "tolerans içinde gözlenen bant yok"},
        {"Durum": "fazla", "Beklenen bp": None, "Beklenen parçalar": "", "Gözlenen bp": 1301, "Gözlenen bant no": 1,
         "% hata": None, "Not": "beklenmeyen bant"},
    ])
    before = table.copy()
    shown = screen_matching_table(table)
    assert shown.to_dict("records") == [
        {"Durum": "eşleşti", "Beklenen bp": "698", "Beklenen parçalar": "698", "Gözlenen bp": "700",
         "Gözlenen bant no": "2", "% hata": "0.28", "Not": "—"},
        {"Durum": "eksik", "Beklenen bp": "452", "Beklenen parçalar": "452", "Gözlenen bp": "—", "Gözlenen bant no": "—",
         "% hata": "—", "Not": "tolerans içinde gözlenen bant yok"},
        {"Durum": "fazla", "Beklenen bp": "—", "Beklenen parçalar": "—", "Gözlenen bp": "1301", "Gözlenen bant no": "1",
         "% hata": "—", "Not": "beklenmeyen bant"},
    ]
    pd.testing.assert_frame_equal(table, before)  # the original table is not touched


def test_partial_example_matching_table_on_screen() -> None:
    at = _run_example(EXAMPLE_PARTIAL)
    shown = next(df.value for df in at.dataframe if "Durum" in df.value.columns)
    text = shown.astype(str).to_numpy().ravel().tolist()
    assert "None" not in text and "nan" not in text and "698.00" not in text
    extra = shown[shown["Durum"] == "fazla"].iloc[0]
    assert extra["Beklenen bp"] == "—" and extra["% hata"] == "—" and extra["Gözlenen bp"] == "1301"
    assert "698" in shown["Beklenen bp"].tolist()
    # the stored outcome table (report, JSON/CSV) keeps numbers and empty values
    stored = at.session_state["comparison_result"].table()
    assert stored["Beklenen bp"].isna().sum() == 1 and stored["Beklenen bp"].dtype.kind == "f"
