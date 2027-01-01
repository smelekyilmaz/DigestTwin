"""End-to-end UI tests of Module 04 with Streamlit AppTest (synthetic gels only)."""

from __future__ import annotations

from pathlib import Path

from streamlit.testing.v1 import AppTest

from tests.nav import goto_index, make_synthetic, screen_table

from digesttwin.image.labels import GelLabel, LabelLane
from digesttwin.image.synthetic import TEST_LADDER_NAME, SyntheticSettings, generate
from ui.tab4 import IMAGE_KEY, NO_LADDER

APP = str(Path(__file__).resolve().parents[1] / "app.py")
T = 60


def _goto(at: AppTest, index: int) -> AppTest:
    return goto_index(at, index, timeout=T)


def _text(at: AppTest) -> str:
    return " ".join(m.value for m in (*at.markdown, *at.info, *at.caption, *at.warning, *at.success, *at.error))


def _result_table(at: AppTest):
    """The full band table (RealGelAnalysis.table(), as in the report). arayuz-siyah: the screen shows a short HTML
    band table ("bands", one row per sample lane, no ladder rows); the full one is read from the stored result when
    the band section is on screen."""
    if not any(h.value == "Bulunan bantlar" for h in at.subheader) or "realgel_result" not in at.session_state:
        return None
    return at.session_state["realgel_result"].table()


def _synthetic(seed: int = 1) -> AppTest:
    # arayuz-sade: the "Sentetik örnek üret" box left the screen; the same generator is called by the helper
    at = _goto(AppTest.from_file(APP).run(timeout=T), 3)
    return make_synthetic(at, seed=seed)


def test_empty_screen() -> None:
    at = _goto(AppTest.from_file(APP).run(timeout=T), 3)
    assert not at.exception, [e.value for e in at.exception]
    assert "Henüz görüntü yok" in _text(at)


def test_synthetic_example_end_to_end() -> None:
    at = _synthetic()
    assert not at.exception, [e.value for e in at.exception]
    text = _text(at)
    assert "SENTETİK görüntü" in text and "TEST MERDİVENİ — gerçek değil" in text
    assert at.selectbox(key="gel4_ladder").value == TEST_LADDER_NAME
    table = _result_table(at)
    assert table is not None and len(table) >= 8
    assert set(table["Merdiven"]) == {TEST_LADDER_NAME}
    samples = table[~table["Merdiven şeridi"]]
    assert samples["Tahmini bp"].notna().all() and set(samples["Kalibrasyon durumu"]) == {"kalibrasyon içinde"}
    metrics = {m.label: m.value for m in at.metric}
    assert float(metrics["Precision"]) >= 0.95 and float(metrics["Recall"]) >= 0.95
    assert len(at.get("download_button")) == 0  # arayuz-sade: Module 04 downloads moved to the report (Module 05)
    assert not at.button(key="send_compare").disabled  # Stage 5: enabled


def test_new_image_removes_old_result() -> None:
    at = _synthetic(1)
    first = at.session_state["realgel_result"]
    make_synthetic(at, seed=2)
    assert not at.exception
    second = at.session_state["realgel_result"]
    assert second.image_sha != first.image_sha
    assert at.session_state["p_gel4_lane_rows"]["base"] != ""  # edits were rebuilt for the new image


def _with_image(label: GelLabel | None) -> AppTest:
    gel = generate(SyntheticSettings(seed=4))
    at = AppTest.from_file(APP)
    at.session_state[IMAGE_KEY] = {"data": gel.png, "name": "foto.png", "label": label, "origin": "yüklenen dosya"}
    at.run(timeout=T)
    return _goto(at, 3)


def test_test_ladder_not_offered_for_real_labelled_image() -> None:
    real = GelLabel("foto.png", "laboratuvar fotoğrafı (test)", "gerçek", (LabelLane("Şerit 1", 30, 74),))
    at = _with_image(real)
    assert not at.exception, [e.value for e in at.exception]
    options = at.selectbox(key="gel4_ladder").options
    # only sourced ladders from config/ladders.yaml, never the synthetic test ladder
    assert TEST_LADDER_NAME not in options and options[0] == NO_LADDER
    sourced = ("N0550", "10787018", "SM0311", "Lambda DNA/HindIII", "G2101", "Meridian", "DL2000",
               "markası yazılmamış")
    assert [o for o in options[1:] if any(s in o for s in sourced)] == options[1:] and len(options) == 9
    table = _result_table(at)
    assert table is not None and table["Tahmini bp"].isna().all()  # no ladder chosen -> no bp
    assert "SENTETİK görüntü" not in _text(at)


def test_test_ladder_not_offered_for_unlabelled_image() -> None:
    at = _with_image(None)
    assert TEST_LADDER_NAME not in at.selectbox(key="gel4_ladder").options
    # arayuz-siyah: the user's own photo carries no "etiketsiz" label on screen (the report keeps it)
    assert "etiketsiz" not in _text(at)


def test_calibration_method_selectable_default_local() -> None:
    at = _synthetic()
    radio = at.radio(key="gel4_method")
    assert list(radio.options) == ["Yerel interpolasyon (noktadan noktaya)", "Doğrusal", "2. derece",
                                   "Yerel ters ilişki (Southern)"]
    assert radio.value == "local"
    # arayuz-sade: the calibration chart and its caption (method, R², LOO) left the screen; they are in the report
    from digesttwin.compare.report import collect, to_html

    def cal_text() -> str:
        return to_html(collect(analysis_id="t", real=at.session_state["realgel_result"]))

    assert "yerel interpolasyon" in cal_text() and "tanımsız" in cal_text()  # R² undefined for interpolation
    before = _result_table(at)["Tahmini bp"].tolist()
    radio.set_value("linear").run(timeout=T)
    assert not at.exception, [e.value for e in at.exception]
    assert "R² = " in cal_text() and "doğrusal" in cal_text()
    assert _result_table(at)["Tahmini bp"].notna().sum() == sum(v == v and v is not None for v in before)
    at.radio(key="gel4_method").set_value("southern").run(timeout=T)  # fourth method, selectable
    assert not at.exception, [e.value for e in at.exception]
    assert "Elder ve Southern 1983" in cal_text() and "yerel uyumlar" in cal_text()


def test_returning_to_module_04_restores_the_method() -> None:
    """Leave Module 04 and come back: the remembered band method is restored without an error (before this was
    fixed, the restore got a function instead of the option list and the page failed with a TypeError)."""
    at = _synthetic()
    assert not at.exception, [e.value for e in at.exception]
    method = at.radio(key="gel4_band_method").value
    at = _goto(at, 2)
    at = _goto(at, 3)
    assert not at.exception, [e.value for e in at.exception]
    assert at.radio(key="gel4_band_method").value == method


def test_band_table_has_one_row_per_sample_lane() -> None:
    """arayuz-siyah: Şerit | Bant sayısı | Boylar, one row per sample lane, the ladder lane not listed."""
    at = _synthetic()
    rows = screen_table(at, "bands")
    analysis = at.session_state["realgel_result"]
    names = [lane.name for i, lane in enumerate(analysis.lanes) if i != analysis.ladder_lane]
    assert [r[0] for r in rows] == names
    table = analysis.table()
    for name, count, sizes in rows:
        own = table[table["Şerit"] == name]
        assert int(count) == len(own)
        if len(own) and own["Tahmini bp"].notna().all():
            assert sizes == " · ".join(str(int(v)) for v in own["Tahmini bp"]) + " bp"
