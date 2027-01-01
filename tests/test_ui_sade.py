"""Simplified screens (arayuz-sade, 2026-12-30): what stays on screen, what moved to the report, and the report's
new parts (cover, "Bu adım çalıştırılmadı", user notes escaped, GA search line, offline PDF)."""

from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace

import pytest
from streamlit.testing.v1 import AppTest

from digesttwin.compare.report import AUTHORS, MISSING, NO_NOTES, collect, section_titles, to_html, to_markdown
from digesttwin.digest import digest
from digesttwin.models import SequenceRecord
from digesttwin.sequence_io import parse_input
from tests.nav import fragment_lengths, open_module_01
from ui import pdf_export
from ui.sidebar import FOOTER_COPYRIGHT, FOOTER_NOTE
from ui.tab1 import INPUT_FILE, INPUT_TEXT, TOPOLOGY_HINT, UPLOAD_RECORD
from ui.tab2 import search_summary

ROOT = Path(__file__).resolve().parents[1]
APP = str(ROOT / "app.py")
PBAD24 = ROOT / "data" / "sequences" / "pBAD24_X81837.1.fasta"
T = 60


# --- screens ---------------------------------------------------------------

def test_home_has_no_example_buttons_and_footer_text() -> None:
    at = AppTest.from_file(APP)
    at.run(timeout=T)
    assert not at.exception
    keys = {b.key for b in at.button}
    assert "home_start" in keys and not any(k and k.startswith("home_ex_") for k in keys)
    assert not at.expander  # no closed boxes on the start page
    html = " ".join(str(h.proto.body) for h in at.get("html"))
    assert FOOTER_COPYRIGHT in html and "Merve Sude Kaya" in html and "Sümeyye Melek Yılmaz" in html
    assert FOOTER_NOTE in html


def test_module_01_inputs_are_text_and_fasta_only() -> None:
    at = open_module_01(APP, timeout=T)
    assert at.radio(key="input_mode").options == [INPUT_TEXT, INPUT_FILE]
    assert "dna_source" not in {r.key for r in at.radio}  # DNA source fixed to "bilinmiyor"
    assert any(c.value == TOPOLOGY_HINT for c in at.caption)
    assert all("katalog dışı" not in o for o in at.multiselect(key="enzymes").options)


def test_pbad24_fasta_upload_hindiii_vspi_gives_3406_and_1136() -> None:
    """The FASTA upload path: the file is read as the uploader does (UTF-8 text, name = file stem) and kept in the
    session; AppTest cannot press the uploader itself."""
    text = PBAD24.read_text(encoding="utf-8")
    record = parse_input(text, name=PBAD24.stem)
    at = open_module_01(APP, timeout=T)
    at.session_state[UPLOAD_RECORD] = record
    at.radio(key="input_mode").set_value(INPUT_FILE).run(timeout=T)
    at.radio(key="topology").set_value("Halkasal").run(timeout=T)
    at.multiselect(key="enzymes").select("HindIII").select("VspI").run(timeout=T)
    at.button(key="run_digest").click().run(timeout=T)
    assert not at.exception, [e.value for e in at.exception]
    frags = fragment_lengths(at)  # arayuz-siyah: HTML fragment table
    assert sorted(frags, reverse=True) == [3406, 1136]
    assert sum(frags) == len(record.sequence) == 4542
    assert not at.expander  # restriction map and downloads moved to the report


# --- report ----------------------------------------------------------------

def _seq() -> str:
    return "A" * 300 + "TCTAGA" + "C" * 500 + "TCTAGA" + "G" * 200


def test_not_run_steps_say_so_and_cover_names_the_team() -> None:
    record = SequenceRecord("ornek", _seq(), "kullanıcı girdisi")
    d = digest(record.sequence, ["XbaI"], False)
    report = collect(analysis_id="x", record=record, circular=False, digest=d)
    page = to_html(report)
    assert MISSING == "Bu adım çalıştırılmadı"
    sections = dict(zip(section_titles(report), report.sections))
    for title in ("GA sonucu", "Puan karnesi", "Yöntem karşılaştırması", "Nesil grafiği", "Sanal jel",
                  "Orijinal görüntü", "Gerçek jel analizi", "Bant tablosu", "Uyum puanı"):
        assert sections[title].empty, title
    assert f'<p class="missing">{MISSING}</p>' in page
    assert not sections["Restriksiyon haritası"].empty and "GC oranı:" in page
    assert all(name in page for name in AUTHORS) and "<h1>DigestTwin</h1>" in page
    order = section_titles(report)
    assert order.index("DNA bilgisi") < order.index("Restriksiyon haritası") < order.index("GA sonucu") \
        < order.index("Sanal jel") < order.index("Gerçek jel analizi") < order.index("Uyum puanı") \
        < order.index("Uzman sistem açıklamaları") < order.index("Notlar") < order.index("Yöntemler") \
        < order.index("Sınırlılıklar")


def test_notes_are_shown_as_text_and_escaped() -> None:
    note = "Jel 45 dk koşturuldu.\n<script>alert(1)</script> & <b>kalın</b>"
    page = to_html(collect(analysis_id="n", notes=note))
    assert "<script>alert(1)</script>" not in page and "<b>kalın</b>" not in page
    assert "<p>Jel 45 dk koşturuldu.</p>" in page
    assert "&lt;script&gt;alert(1)&lt;/script&gt; &amp; &lt;b&gt;kalın&lt;/b&gt;" in page
    assert "&lt;script&gt;" in to_markdown(collect(analysis_id="n", notes=note))
    assert NO_NOTES in to_html(collect(analysis_id="bos"))


def _res(space: int, tried: int, best: float, optimum: float | None, combo=("EcoRI",), opt_combo=("XbaI",)):
    ga = SimpleNamespace(unique_evaluations=tried, best=SimpleNamespace(total=best, combo=combo))
    opt = None if optimum is None else SimpleNamespace(total=optimum, combo=opt_combo)
    return SimpleNamespace(space=space, ga=ga, optimum=opt, exhaustive_note="uzay çok büyük")


def test_search_summary_line_uses_the_run_numbers() -> None:
    assert search_summary(_res(175, 66, 0.95, 0.95)) == "175 kombinasyonun 66'sı denenerek bulundu; tam aramayla doğrulandı."
    gap = search_summary(_res(175, 40, 0.90, 0.95))
    assert "doğrulandı" not in gap and "fark 0.05" in gap and "XbaI" in gap
    assert "tam arama yapılmadı (uzay çok büyük)" in search_summary(_res(2625, 120, 0.9, None))


def test_edge_prints_the_report_to_pdf_offline() -> None:
    if pdf_export.find_edge() is None:
        pytest.skip("Microsoft Edge bu bilgisayarda yok; PDF düğmesi gösterilmez, HTML rapor kalır.")
    page = to_html(collect(analysis_id="pdf", notes="Türkçe karakterler: ğüşıöç İ"))
    data, reason = pdf_export.html_to_pdf(page)
    assert reason == "" and data is not None and data.startswith(b"%PDF") and len(data) > 1000
