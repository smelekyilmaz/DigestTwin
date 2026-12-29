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
from ui.sidebar import MODULE_COMPARE, MODULE_DNA, MODULE_GA, MODULE_HOME, MODULE_REALGEL, MODULES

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
    assert {b.label for b in at.button if b.key in expected} == {"Çalıştır"}
    html = " ".join(h.proto.body for h in at.get("html"))
    assert "Uyumlu örnek (sentetik)" in html and "Sorunlu örnek (sentetik)" in html
    assert "Örnek deneyler" in [s.value for s in at.subheader]


def test_real_gel_button_hidden_without_the_file(monkeypatch) -> None:
    monkeypatch.setattr(examples, "REAL_GEL", Path("yok") / "1_Thermo.tif")
    at = _start()
    assert "home_ex_gercek" not in {b.key for b in at.button}
    assert [e.key for e in examples.available_examples()] == [examples.EXAMPLE_PBAD, EXAMPLE_MATCH, EXAMPLE_PARTIAL]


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


def test_score_ring_fill_and_no_delta_arrow() -> None:
    from ui.tab5 import score_ring

    assert 'style="--p:74.00%"' in score_ring(74.0)  # filled by the real score
    empty = score_ring(None)  # no score: no fill and no 0, "hesaplanmadı" instead
    assert "hesaplanmadı" in empty and "--p" not in empty and ">0<" not in empty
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


@pytest.mark.skipif(not examples.pbad_available(), reason="pBAD24 örneğinin dosyaları yok")
def test_pbad24_example_is_first_and_computes_every_step() -> None:
    """Gerçek deney (pBAD24), 2026-12-26: real files, the app's own digest, SM0311 mapped by hand to 10000–750 bp."""
    from ui.tab1 import outside_catalog

    assert examples.EXAMPLES[0].key == examples.EXAMPLE_PBAD
    assert [e.caption for e in examples.EXAMPLES] == [
        "Makaleden gerçek jel; beklenen bantlarla karşılaştırılır.",
        "Bilgisayarda üretilmiş jel; bütün bantlar beklendiği gibi.",
        "Enzim tam kesmemiş; uygulama olası nedeni gösterir.",
        "Gerçek laboratuvar fotoğrafı; yalnızca bant bulma."]
    assert examples.pbad_ladder_bp() == [10000, 8000, 6000, 5000, 4000, 3500, 3000, 2500, 2000, 1500, 1000, 750]
    assert list(outside_catalog(["HindIII", "VspI", "Yok"], {})) == ["HindIII", "VspI"]

    at = _start()
    assert [b.key for b in at.button if b.key and b.key.startswith("home_ex_")][0] == "home_ex_pbad24"
    captions = [c.value for c in at.caption]
    assert all(e.caption in captions for e in examples.available_examples())
    at.button(key="home_ex_pbad24").click().run(timeout=T)
    assert not at.exception, [e.value for e in at.exception]
    assert current_page(at) == MODULE_COMPARE
    digest = at.session_state["digest_result"]
    assert digest.sequence_length == 4542 and digest.circular and sorted(digest.fragment_lengths) == [1136, 3406]
    real = at.session_state["realgel_result"]
    assert real.ladder.name == examples.PBAD_LADDER and real.calibration is not None
    assert real.calibration.bp_range == (750, 10000)
    assert at.selectbox(key="cmp_lane").value == examples.PBAD_LANE
    note = next(i.value for i in at.info if "Örnek deney — Gerçek deney (pBAD24)" in i.value)
    assert "Ilosvai vd., 2023, IJMS 24:14190, Şekil 7" in note and "CC BY 4.0" in note and "6. şerittir" in note
    details = " ".join(md.value for md in at.markdown)
    assert "bizim çıkarımımızdır" in details and "büyük olasılıkla" in details and "genel bir başarı ölçüsü değildir" in details
    for key in FPS:
        assert at.session_state[key], key
    # opening every module afterwards recomputes nothing different (Module 01 keeps VspI, 04 keeps the mapping)
    before = {k: at.session_state[k] for k in FPS}
    for page in MODULES:
        goto(at, page, timeout=T)
        assert not at.exception, (page, [e.value for e in at.exception])
    assert {k: at.session_state[k] for k in FPS} == before


def test_mapping_done_note_only_for_a_complete_mapping_with_calibration() -> None:
    """Module 04, 2026-12-26: counts differ but every ladder band found is mapped and calibrated -> calm note."""
    from types import SimpleNamespace

    from digesttwin.gel.ladders import load_ladders
    from ui.tab4 import mapping_done_note, possessive

    ladder = load_ladders().get(examples.PBAD_LADDER)
    bps = examples.pbad_ladder_bp()
    mapping = [(100.0 + 10 * i, bp) for i, bp in enumerate(bps)]
    calibrated, failed = SimpleNamespace(calibration=object()), SimpleNamespace(calibration=None)
    assert mapping_done_note(ladder, mapping, calibrated) == \
        "Model, merdivenin 14 bandından 12'sini buldu; eşleme elle yapıldı (10000–750 bp)."
    assert mapping_done_note(ladder, mapping[1:], calibrated).startswith("Model, merdivenin 14 bandından 11'ini buldu")
    saved = mapping[:-1] + [(300.0, None)]  # a saved mapping's "eşleme yok" row is deliberate, not incomplete
    assert mapping_done_note(ladder, saved, calibrated, saved=True) == (
        "Model, merdivenin 14 bandından 11'ini buldu; kayıtlı eşleme kullanıldı (10000–1000 bp). "
        "1 leke merdiven bandı sayılmadı (kayıtlı eşlemede 'eşleme yok').")
    assert mapping_done_note(ladder, mapping[:-1] + [(300.0, None)], calibrated) is None  # incomplete
    assert mapping_done_note(ladder, mapping, failed) is None  # invalid mapping: no calibration
    assert mapping_done_note(ladder, None, calibrated) is None and mapping_done_note(ladder, [], calibrated) is None
    assert [possessive(n) for n in (1, 2, 3, 6, 9, 10, 12, 14, 20, 40, 100, 1000)] == \
        ["1'i", "2'si", "3'ü", "6'sı", "9'u", "10'u", "12'si", "14'ü", "20'si", "40'ı", "100'ü", "1000'i"]


@pytest.mark.skipif(not examples.pbad_available(), reason="pBAD24 örneğinin dosyaları yok")
def test_pbad24_module_04_calm_note_and_red_warning_when_the_mapping_is_emptied() -> None:
    from ui.tab4 import MAP_ROWS, NO_MAP

    at = _run_example(examples.EXAMPLE_PBAD)
    goto(at, MODULE_REALGEL, timeout=T)
    assert not at.exception, [e.value for e in at.exception]
    assert "Model, merdivenin 14 bandından 12'sini buldu; eşleme elle yapıldı (10000–750 bp)." in [i.value for i in at.info]
    assert not any("Otomatik eşleme yapılmadı" in e.value for e in at.error)
    m = _metrics(at)
    assert m["Şerit sayısı"] == "6" and m["Bant sayısı"] == "21"
    # the same image with the mapping table emptied: the red warning stays
    stored = at.session_state[MAP_ROWS]
    at.session_state[MAP_ROWS] = {"base": stored["base"], "rows": [{**r, "bp": NO_MAP} for r in stored["rows"]]}
    at.run(timeout=T)
    assert any("Otomatik eşleme yapılmadı" in e.value for e in at.error)
    assert not any("eşleme elle yapıldı" in i.value for i in at.info)


@pytest.mark.skipif(not examples.pbad_available(), reason="pBAD24 örneğinin dosyaları yok")
def test_pbad24_report_and_screens_name_the_literature_sources() -> None:
    from digesttwin.compare.report import LITERATURE_LABEL
    from ui.tab1 import INPUT_TEXT

    at = _run_example(examples.EXAMPLE_PBAD)
    outcome = at.session_state["comparison_result"]
    m = _metrics(at)
    assert outcome.fuzzy.score == pytest.approx(100.0)
    assert [m["Eşleşen (yeşil)"], m["Eksik (kırmızı)"], m["Fazla (turuncu)"]] == ["2", "0", "0"]
    assert any(LITERATURE_LABEL in c.value and "DNA: pBAD24 (X81837.1) (4542 bp" in c.value for c in at.caption)
    assert at.session_state["dna_record"].name == "X81837.1"  # stored record unchanged; only the shown name differs
    details = next(e for e in at.expander if e.label == "Bu örnek hakkında ayrıntılar")
    assert not details.proto.expanded  # starts closed
    prov = examples.provenance(at.session_state)
    report = collect(analysis_id="t", record=at.session_state["dna_record"], circular=True,
                     digest=at.session_state["digest_result"], real=at.session_state["realgel_result"],
                     outcome=outcome, provenance=prov)
    for page in (to_html(report), to_markdown(report)):
        for text in ("Ilosvai vd., 2023, IJMS 24:14190, Şekil 7, DOI 10.3390/ijms241814190, CC BY 4.0", "kırpılmıştır",
                     "NCBI GenBank X81837.1", "bizim çıkarımımızdır", "Gösterim için Şerit 2 seçildi",
                     "1 bp fark büyük olasılıkla", f"Veri etiketi: {LITERATURE_LABEL}", f"Kaynak etiketi: {LITERATURE_LABEL}",
                     "elle çizilmiş bant etiketi yok", "Ad: pBAD24 (X81837.1)", "pBAD24 (X81837.1) (4542 bp, halkasal)"):
            assert text in page, text
        assert "kullanıcı girdisi" not in page and "etiketsiz (kullanıcı görüntüsü)" not in page
    goto(at, MODULE_REALGEL, timeout=T)
    assert any(f"veri etiketi: **{LITERATURE_LABEL}; elle çizilmiş bant etiketi yok**" in md.value for md in at.markdown)
    assert not any("etiketsiz" in c.value for c in at.caption)
    goto(at, MODULE_DNA, timeout=T)  # Module 01
    assert at.session_state["p_input_mode"] == INPUT_TEXT
    assert any(md.value.startswith("**pBAD24 (X81837.1)** · kaynak etiketi: `" + LITERATURE_LABEL) for md in at.markdown)
    goto(at, MODULE_GA, timeout=T)  # Module 02
    # DNA chips (name) and the caption under them (source label) in the "Arama ayarları" card
    assert any('<span class="dt-cip">pBAD24 (X81837.1)</span>' in h.proto.body for h in at.get("html"))
    assert any(f"kaynak etiketi: `{LITERATURE_LABEL}`" in c.value for c in at.caption)


def test_provenance_only_while_the_example_data_is_in_use() -> None:
    """A user's own files keep the plain labels; another DNA drops the DNA part and the example notes."""
    from digesttwin.compare.report import Provenance
    from digesttwin.models import LABEL_USER
    from digesttwin.sequence_io import parse_input
    from ui.session import DNA_RECORD
    from ui.tab4 import IMAGE_KEY

    assert examples.provenance({}) is None
    user = parse_input(">x\nAAAATCTAGAAAAA")
    report = to_markdown(collect(analysis_id="t", record=user, circular=False))
    assert f"Kaynak etiketi: {LABEL_USER}" in report and "Ilosvai" not in report
    if not examples.pbad_available():
        pytest.skip("pBAD24 örneğinin dosyaları yok")
    state: dict = {}
    examples.run_example(state, examples.EXAMPLE_PBAD)
    full = examples.provenance(state)
    assert full.dna_label and full.image_label and len(full.sources) == 3 and full.notes
    state[DNA_RECORD] = user  # the user typed another DNA in Module 01
    part = examples.provenance(state)
    assert part.dna_label is None and part.dna_name is None and part.notes == () and part.sources == (examples.PBAD_IMAGE_SOURCE,
                                                                          examples.NO_HAND_LABEL)
    assert examples.dna_label(state, user) == LABEL_USER
    state[IMAGE_KEY] = {**state[IMAGE_KEY], "data": b"baska"}  # and uploaded another image
    assert examples.provenance(state) is None and isinstance(full, Provenance)


@pytest.mark.skipif(not examples.real_gel_available(), reason="1_Thermo.tif bu bilgisayarda yok (GelGenie verisi, depoda değil)")
def test_real_gel_example_report_names_its_source() -> None:
    state: dict = {}
    examples.run_example(state, EXAMPLE_REAL)
    prov = examples.provenance(state)
    assert prov.image_label is None and prov.dna_label is None  # label file says "gerçek"; no DNA in this example
    page = to_html(collect(analysis_id="t", real=state["realgel_result"], provenance=prov))
    assert "1_Thermo.tif" in page and "Zenodo DOI 10.5281/zenodo.14641949" in page and "CC BY 4.0" in page
    assert "Veri etiketi: gerçek" in page
    assert len(state["realgel_result"].lanes) == 12 and len(state["realgel_result"].bands) == 218
