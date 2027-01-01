"""Top menu, ✓ marks and start page (Streamlit AppTest, synthetic DNA)."""

from __future__ import annotations

from pathlib import Path

from streamlit.testing.v1 import AppTest

from tests.nav import (current_page, enter_demo, gel4_counts, goto, html_text, make_synthetic, open_module_01,
                       screen_table)
from ui.home import HERO_LINES, HERO_TITLE, NOTE, PREVIEW_LABEL, STEPS
from ui.sidebar import MENU_LABELS, STEP_HEADINGS, MODULE_DNA, MODULE_GA, MODULE_GEL, MODULE_HOME, MODULES, PAGES

APP = str(Path(__file__).resolve().parents[1] / "app.py")
T = 60
SEQ = "AAAATCTAGAAAAA"
# arayuz-siyah: the example site's menu names (no step numbers); a valid step gets "✓ " in front
EXPECTED_LABELS = ["Başlangıç", "DNA ve enzimler", "Enzim kombinasyonu", "Sanal jel", "Gerçek jel analizi",
                   "Karşılaştırma"]


def _menu(at: AppTest) -> list:
    return [at.button(key=f"nav_btn_{i}") for i in range(len(PAGES))]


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
    assert at.button(key="reset_session").label == "Sıfırla"


def test_selected_menu_button_is_primary() -> None:
    at = AppTest.from_file(APP).run(timeout=T)
    assert [b.proto.type for b in _menu(at)] == ["primary"] + ["secondary"] * 5
    at = goto(at, MODULE_GEL, timeout=T)
    assert current_page(at) == MODULE_GEL
    assert [b.proto.type for b in _menu(at)] == ["secondary"] * 3 + ["primary"] + ["secondary"] * 2


def test_start_page_texts_and_start_button() -> None:
    at = AppTest.from_file(APP).run(timeout=T)
    html = _html(at)
    # arayuz-siyah: the title is drawn on three lines (as in the example site), so its lines are checked
    assert HERO_TITLE == "Deneyini planla, sonucu tahmin et, gerçek jelle doğrula"
    assert " ".join(HERO_LINES).rstrip(".") == HERO_TITLE and all(line in html for line in HERO_LINES)
    assert all(title in html for title, _ in STEPS)
    # every step preview is labelled as an example view (its numbers are not this session's results)
    assert html.count(PREVIEW_LABEL) == len(STEPS) == 5
    assert {f"home_step_{i}" for i in range(1, 6)} | {"home_start_end"} <= {b.key for b in at.button}
    assert NOTE == "Eğitim ve araştırma amaçlıdır; laboratuvar doğrulamasının yerini almaz." and NOTE in html
    at.button(key="home_start").click().run(timeout=T)
    assert not at.exception
    assert current_page(at) == MODULE_DNA
    assert at.title[0].value == "DNA ve enzimler"


def test_start_button_keeps_existing_inputs_and_result() -> None:
    at = _digest()
    at = goto(at, MODULE_HOME, timeout=T)
    at.button(key="home_start").click().run(timeout=T)
    assert at.text_area(key="dna_text").value == SEQ
    assert at.multiselect(key="enzymes").value == ["XbaI"]
    assert screen_table(at, "cuts") is not None
    assert _labels(at)[1].startswith("✓ ")


def test_check_marks_follow_valid_results() -> None:
    at = AppTest.from_file(APP).run(timeout=T)
    assert not any("✓" in label for label in _labels(at))
    at = _digest()
    labels = _labels(at)
    assert labels[1] == "✓ DNA ve enzimler" and not any("✓" in x for i, x in enumerate(labels) if i != 1)
    at = goto(at, MODULE_GEL, timeout=T)  # the 01 lane makes a virtual gel
    assert _labels(at)[3] == "✓ Sanal jel"
    at = goto(at, MODULE_DNA, timeout=T)
    at.text_area(key="dna_text").input(SEQ + "GG").run(timeout=T)  # DNA changed -> both results stale
    assert not any("✓" in label for label in _labels(at))


def test_reset_clears_marks_and_returns_to_start() -> None:
    at = _digest()
    at.button(key="reset_session").click().run(timeout=T)
    assert not at.exception
    assert current_page(at) == MODULE_HOME
    assert not any("✓" in label for label in _labels(at))


def test_module_titles_match_menu() -> None:
    at = AppTest.from_file(APP).run(timeout=T)
    for page in MODULES:
        at = goto(at, page, timeout=T)
        assert at.title[0].value == STEP_HEADINGS[page], page


def test_redirect_button_opens_module_01() -> None:
    at = goto(AppTest.from_file(APP).run(timeout=T), MODULE_GA, timeout=T)  # no DNA yet
    assert at.button(key="goto_dna_tab2").label == "DNA ve enzimler →"
    at.button(key="goto_dna_tab2").click().run(timeout=T)
    assert current_page(at) == MODULE_DNA


def test_module_01_result_buttons() -> None:
    at = _digest()
    assert at.multiselect(key="enzymes").placeholder == "Enzim seçin"
    # arayuz-siyah: the metric row became the result area and the DNA summary
    assert screen_table(at, "cuts") == [["XbaI", "5"]] and len(screen_table(at, "fragments")) == 2
    assert f"<b>{len(SEQ)} bp</b><small>uzunluk</small>" in html_text(at)
    at.button(key="goto_ga_tab1").click().run(timeout=T)
    assert current_page(at) == MODULE_GA
    at = goto(at, MODULE_DNA, timeout=T)
    at.button(key="send_gel_tab1").click().run(timeout=T)
    assert current_page(at) == MODULE_GEL


def test_module_02_turkish_score_and_details_section() -> None:
    at = open_module_01(APP, timeout=T)
    at.text_area(key="dna_text").input(SEQ).run(timeout=T)
    at = goto(at, MODULE_GA, timeout=T)
    at.button(key="run_ga").click().run(timeout=T)
    labels = [m.label for m in at.metric]
    assert "Uygunluk puanı (0–1)" in labels and "Fitness" not in labels
    card = screen_table(at, "ga_card")  # arayuz-siyah: HTML score card
    assert [r[0] for r in card] == ["Parça sayısı", "Bant ayrımı", "Enzim sayısı", "Boy aralığı", "Toplam"]
    # the method comparison and the generation chart are in the report
    assert {"Puan karnesi", "En iyi 5 seçenek"} <= {h.value for h in at.subheader}
    assert not any(e.label.startswith("Ayrıntılı sonuçlar") for e in at.expander)


def test_module_03_has_button_to_real_gel() -> None:
    at = goto(_digest(), MODULE_GEL, timeout=T)
    at.button(key="goto_realgel_tab3").click().run(timeout=T)
    assert current_page(at) == MODULES[3]


def test_tint_mask_only_changes_mask_pixels() -> None:
    import numpy as np

    from ui.mask_overlay import tint_mask
    processed = np.full((6, 6), 128 / 255.0)
    marked = np.full((6, 6, 3), 128, np.uint8)
    marked[0, :] = (90, 160, 255)  # lane box line (annotation)
    mask = np.zeros((6, 6), np.uint8)
    mask[0:3, 0:3] = 1
    out = tint_mask(marked, processed, mask)
    assert (out[0, 0] == marked[0, 0]).all()            # annotation stays on top
    assert out[1, 1, 0] > 128 and out[1, 1, 1] < 128    # mask pixel tinted red
    assert (out[4:, 4:] == marked[4:, 4:]).all()        # outside the mask unchanged
    assert (marked[1, 1] == 128).all()                  # input not modified


def test_module_04_tint_option_only_with_model_mask() -> None:
    at = goto(AppTest.from_file(APP).run(timeout=T), MODULES[3], timeout=T)
    assert at.get("file_uploader")  # empty screen: the upload card
    make_synthetic(at)
    assert not at.exception, [e.value for e in at.exception]
    assert any(c.key == "gel4_tint_mask" for c in at.checkbox)  # model mask -> option shown
    at.checkbox(key="gel4_tint_mask").check().run(timeout=T)
    assert not at.exception, [e.value for e in at.exception]
    at.radio(key="gel4_band_method").set_value("classic").run(timeout=T)
    assert not any(c.key == "gel4_tint_mask" for c in at.checkbox)  # classic: no mask, no option
    lanes, bands = gel4_counts(at)  # arayuz-siyah: counts in the panel header, not metrics
    assert lanes > 0 and bands > 0


def test_module_03_selects_digest_and_ga_lanes_by_default() -> None:
    at = _digest()
    at = goto(at, MODULE_GA, timeout=T)
    at.button(key="run_ga").click().run(timeout=T)
    at = goto(at, MODULE_GEL, timeout=T)
    chosen = at.multiselect(key="gel_lanes").value
    assert len(chosen) == 2 and any(c.startswith("digest:") for c in chosen) and any(c.startswith("ga:") for c in chosen)


def test_virtual_gel_labels_bands_with_bp_without_ladder() -> None:
    import matplotlib.pyplot as plt

    from digesttwin.gel.virtual_gel import SOURCE_DIGEST, GelVisual, Lane, compute_gel, draw_gel, load_gel_settings
    cfg, _ = load_gel_settings()
    result = compute_gel([Lane("01: XbaI + SmaI uzun ad", (250, 1500), SOURCE_DIGEST)], None, cfg, (100, 10000), "test")
    fig = draw_gel(result, GelVisual())
    texts = [t.get_text() for t in fig.axes[0].texts]
    plt.close(fig)
    assert "250" in texts and "1500" in texts  # bp next to the bands although no ladder is chosen
    left, right = fig.axes[0].get_xlim()
    assert abs((0.5 - left) - (right - 0.5)) < 1e-9  # the single lane is centred


def test_module_04_tint_on_by_default_and_band_table_closed() -> None:
    at = goto(AppTest.from_file(APP).run(timeout=T), MODULES[3], timeout=T)
    make_synthetic(at)
    assert at.checkbox(key="gel4_tint_mask").value is True
    # the band table is open (no closed box); arayuz-siyah: "Bulunan bantlar", an HTML table
    assert any(h.value == "Bulunan bantlar" for h in at.subheader) and screen_table(at, "bands")
    assert not any(e.label.startswith("Bant tablosu") for e in at.expander)


def test_module_05_empty_shows_buttons_and_synthetic_banner_after_flow() -> None:
    at = goto(AppTest.from_file(APP).run(timeout=T), MODULES[4], timeout=T)
    assert at.button(key="goto_dna_tab5") and at.button(key="goto_realgel_tab5")
    at = open_module_01(APP, timeout=T)
    enter_demo(at)  # synthetic 2 000 bp demo DNA, pasted (the demo button left the screen)
    at.button(key="run_digest").click().run(timeout=T)
    at.button(key="send_gel_tab1").click().run(timeout=T)
    at = goto(at, MODULES[3], timeout=T)
    make_synthetic(at)
    at.button(key="send_compare").click().run(timeout=T)
    assert not at.exception, [e.value for e in at.exception]
    assert any("Sentetik örnek, gerçek deney değildir" in w.value for w in at.warning)
    assert not at.expander  # arayuz-sade: tolerance fixed, no closed boxes
    assert "Raporu indir (HTML)" in [b.proto.label for b in at.get("download_button")]
