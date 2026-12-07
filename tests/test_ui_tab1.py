"""End-to-end UI tests of module 01 with Streamlit AppTest (synthetic DNA)."""

from __future__ import annotations

from pathlib import Path

from streamlit.testing.v1 import AppTest

from digesttwin.models import CutSite
from ui.restriction_map import assign_label_levels, draw_linear_map
from ui.tab1 import preview

APP = str(Path(__file__).resolve().parents[1] / "app.py")
# Synthetic: XbaI T^CTAGA at bases 5-10 -> cut after base 5 -> 5 + 9 = 14 bp.
SEQ = "AAAATCTAGAAAAA"


def _run_digest() -> AppTest:
    at = AppTest.from_file(APP).run(timeout=30)
    at.text_area(key="dna_text").input(SEQ).run(timeout=30)
    at.multiselect(key="enzymes").select("XbaI").run(timeout=30)
    at.button(key="run_digest").click().run(timeout=30)
    return at


def _markdown(at: AppTest) -> str:
    return " ".join(m.value for m in at.markdown)


def test_text_input_digest_shows_tables() -> None:
    at = _run_digest()
    assert not at.exception, [e.value for e in at.exception]
    assert "kullanıcı girdisi" in _markdown(at)  # source label visible
    cuts, frags = at.dataframe[0].value, at.dataframe[1].value
    assert list(cuts["Konum"]) == [5]
    assert list(cuts["Enzim(ler)"]) == ["XbaI"]
    assert list(frags["Uzunluk (bp)"]) == [5, 9]
    assert any("GEÇTİ" in s.value for s in at.success)
    assert "Henüz hesaplanmadı" not in _markdown(at)


def test_changing_dna_removes_old_result() -> None:
    at = _run_digest()
    assert len(at.dataframe) == 2
    at.text_area(key="dna_text").input("AAAATCTAGAAAAATCTAGA").run(timeout=30)
    assert not at.exception
    assert len(at.dataframe) == 0
    assert "Henüz hesaplanmadı" in _markdown(at)
    assert any("geçersiz" in i.value for i in at.info)


def test_changing_topology_and_enzymes_removes_old_result() -> None:
    at = _run_digest()
    at.radio(key="topology").set_value("Halkasal").run(timeout=30)
    assert len(at.dataframe) == 0
    at = _run_digest()
    at.multiselect(key="enzymes").select("SmaI").run(timeout=30)
    assert len(at.dataframe) == 0


def test_invalid_dna_shows_turkish_error_and_disables_button() -> None:
    at = AppTest.from_file(APP).run(timeout=30)
    at.text_area(key="dna_text").input("ACGNT").run(timeout=30)
    assert any("Geçersiz karakter 'N' (konum 4)" in e.value for e in at.error)
    assert at.button(key="run_digest").disabled


def test_reset_session_clears_result() -> None:
    at = _run_digest()
    at.sidebar.button(key="reset_session").click().run(timeout=30)
    assert len(at.dataframe) == 0
    assert at.text_area(key="dna_text").value == ""


def test_preview_shortens_long_sequence() -> None:
    long_seq = "A" * 30 + "C" * 1000 + "G" * 30
    shown = preview(long_seq)
    assert shown.startswith("A" * 30) and "G" * 30 in shown and "1.060 bp" in shown
    assert "C" * 31 not in shown
    assert preview("ACGT") == "ACGT"


def test_label_levels_do_not_overlap() -> None:
    positions, widths = [10, 12, 14, 100], [5, 5, 5, 5]
    levels = assign_label_levels(positions, widths, gap=0.5)
    assert levels == [0, 1, 2, 0]
    for row in set(levels):
        spans = sorted((p - w / 2, p + w / 2) for p, w, lv in zip(positions, widths, levels) if lv == row)
        assert all(a[1] < b[0] for a, b in zip(spans, spans[1:]))


def test_map_draws_with_many_cuts() -> None:
    sites = [CutSite(p, ("EcoRI",)) for p in range(10, 1000, 10)]  # 99 cuts -> labels go to table
    fig = draw_linear_map(1000, sites)
    assert "etiketler tabloda" in fig.axes[0].get_xlabel()
