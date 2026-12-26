"""Third UI part (lilac design): Module 03 card-wide screen gel, Module 05 ring, short matching table and data tag.

Display only: the values come from the app's own functions (compute_gel, compare); nothing here is recomputed.
"""

from __future__ import annotations

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

from digesttwin.gel.virtual_gel import (SOURCE_DIGEST, GelVisual, Lane, compute_gel, draw_gel,  # noqa: E402
                                        load_gel_settings, screen_visual)
from ui.tab5 import compact_matching_html, data_chip  # noqa: E402


def test_screen_gel_is_wider_but_bands_keep_their_relative_positions() -> None:
    cfg, visual = load_gel_settings()
    result = compute_gel([Lane("A", (3406, 1136), SOURCE_DIGEST)], None, cfg, (100, 10000), "test")
    screen = screen_visual(result, visual)
    assert screen.height_in == visual.screen_height_in
    assert screen.fixed_width_in >= visual.screen_height_in * visual.screen_aspect
    assert visual.lane_width_in <= screen.lane_width_in <= visual.screen_max_lane_in
    big, small = draw_gel(result, visual), draw_gel(result, screen)
    assert tuple(small.get_size_inches()) == (screen.fixed_width_in, screen.height_in)
    assert small.axes[0].get_ylim() == big.axes[0].get_ylim()  # same relative scale d, same limits
    texts_big = {t.get_text(): t.get_position()[1] for t in big.axes[0].texts}
    texts_small = {t.get_text(): t.get_position()[1] for t in small.axes[0].texts}
    for label in ("10000", "1000", "100"):  # bp axis at d = a − b·log10(bp) in both copies
        assert texts_small[label] == texts_big[label] == result.scale.distance(float(label))
    plt.close(big)
    plt.close(small)


def test_compact_matching_table_colours_and_names_each_status() -> None:
    table = pd.DataFrame([
        {"Durum": "eşleşti", "Beklenen bp": 3406, "Beklenen parçalar": "3406", "Gözlenen bp": 3373,
         "Gözlenen bant no": 1, "% hata": -0.96, "Not": ""},
        {"Durum": "eksik", "Beklenen bp": 1136, "Beklenen parçalar": "1136", "Gözlenen bp": None,
         "Gözlenen bant no": None, "% hata": None, "Not": ""},
        {"Durum": "fazla", "Beklenen bp": None, "Beklenen parçalar": "", "Gözlenen bp": 2100,
         "Gözlenen bant no": 2, "% hata": None, "Not": ""},
    ])
    page = compact_matching_html(table)
    assert '<span class="dt-durum dt-ok">eşleşti</span></td><td>3406</td><td>3373</td><td>−%0,96</td>' in page
    assert '<span class="dt-durum dt-eksik">eksik</span></td><td>1136</td><td>—</td><td>—</td>' in page
    assert '<span class="dt-durum dt-fazla">fazla</span></td><td>—</td><td>2100</td><td>—</td>' in page


def test_data_chip_says_synthetic_real_or_user_image() -> None:
    assert "Sentetik örnek" in data_chip("sentetik", "sentetik")
    assert 'title="Gözlenen veri: Gerçek jel (literatür' in data_chip("etiketsiz (kullanıcı görüntüsü)", "literatür (yayımlanmış makale)")
    assert "Kullanıcı görüntüsü" in data_chip("etiketsiz (kullanıcı görüntüsü)", "etiketsiz (kullanıcı görüntüsü)")
    assert "&lt;b&gt;" in data_chip("gerçek", "<b>")  # escaped


def test_page_is_marked_turkish_and_not_to_be_translated() -> None:
    from pathlib import Path

    from streamlit.testing.v1 import AppTest

    at = AppTest.from_file(str(Path(__file__).resolve().parents[1] / "app.py")).run(timeout=60)
    assert not at.exception
    script = next(h.proto.body for h in at.get("html") if "dt-lang" in h.proto.body)
    assert 'setAttribute("lang", "tr")' in script and 'setAttribute("translate", "no")' in script
    assert "http" not in script  # local only, no request


def test_circular_single_cut_note_only_for_a_matched_single_cut_circular_dna() -> None:
    from types import SimpleNamespace

    from ui.tab5 import CIRCULAR_SINGLE_CUT_NOTE, circular_single_cut_note

    expert = SimpleNamespace(explanations=(), message="")
    match = SimpleNamespace(pairs=(object(),), missing=(), extra=())
    one = SimpleNamespace(fragments=(4542,), match=match, expert=expert)
    assert circular_single_cut_note(one, True) == CIRCULAR_SINGLE_CUT_NOTE
    assert circular_single_cut_note(one, False) is None  # linear DNA
    two = SimpleNamespace(fragments=(3406, 1136), match=SimpleNamespace(pairs=(1, 2), missing=(), extra=()), expert=expert)
    assert circular_single_cut_note(two, True) is None  # two cuts
    extra = SimpleNamespace(fragments=(4542,), match=SimpleNamespace(pairs=(1,), missing=(), extra=(1,)), expert=expert)
    assert circular_single_cut_note(extra, True) is None  # a difference: no note
