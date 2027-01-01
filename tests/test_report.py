"""Downloadable report: content from session results only, embedded images, escaping, offline file."""

from __future__ import annotations

import base64
import re

from digesttwin.compare.report import (EXPERT_NOTE, MISSING, SYNTHETIC_BANNER, collect, section_titles, to_html,
                                       to_markdown)
from digesttwin.digest import digest
from digesttwin.models import SequenceRecord
from tests.test_compare_e2e import _analysis, _compare, _seq

PNG = b"\x89PNG\r\n\x1a\n" + b"\x00" * 16  # stand-in bytes; the report only embeds them


def _full():
    d = digest(_seq(), ["XbaI"], False)
    analysis = _analysis(d.fragment_lengths)
    out = _compare(d.fragment_lengths, analysis)
    record = SequenceRecord("ornek <b>dna</b>", _seq(), "sentetik")
    return d, analysis, out, record


def test_empty_report_says_not_computed_and_invents_nothing() -> None:
    page = to_html(collect(analysis_id="bos"))
    assert page.count(f'<p class="missing">{MISSING}</p>') >= 10
    assert MISSING == "Bu adım çalıştırılmadı"  # arayuz-sade: was "hesaplanmadı"
    assert "Uyum puanı:" not in page and "data:image/png" not in page and SYNTHETIC_BANNER not in page
    for title in ("DNA bilgisi", "Enzimler", "Beklenen parçalar (karşılaştırmada kullanılan)", "GA sonucu", "Sanal jel",
                  "Gerçek jel analizi", "Kalibrasyon", "Beklenen–gözlenen tablosu", "Uyum puanı",
                  "Uzman sistem açıklamaları", "Veri kaynağı", "Sınırlılıklar"):
        assert f"<h2>{title}</h2>" in page, title


def test_full_report_contents_and_images() -> None:
    d, analysis, out, record = _full()
    report = collect(analysis_id="tam", record=record, circular=False, digest=d, real=analysis, outcome=out,
                     marked_png=PNG)
    page = to_html(report)
    assert "Tarih:" in page and f"Uzunluk: {len(_seq())} bp" in page and "XbaI" in page
    assert "800 bp, 1500 bp, 3700 bp" in page  # expected fragments
    assert f"Uyum puanı: {out.fuzzy.score:.1f} / 100" in page
    assert f"Şerit ve bant tespiti: {analysis.band_method}" in page
    assert "Kalibrasyon aralığı:" in page  # calibration status (test ladder, synthetic image)
    assert 'class="st-ok"' in page and "eşleşti" in page  # matching table: colour class and text
    assert EXPERT_NOTE in page and "Sınırlılıklar" in page
    assert "Jel görüntüsü: sentetik" in page and SYNTHETIC_BANNER in page
    # marked gel embedded as base64 PNG; no virtual gel was given -> its section stays "hesaplanmadı"
    assert f'src="data:image/png;base64,{base64.b64encode(PNG).decode()}"' in page
    assert page.count("data:image/png") == 1
    sections = dict(zip(section_titles(report), report.sections))
    assert sections["Sanal jel"].empty and sections["GA sonucu"].empty


def test_report_is_offline_and_escapes_user_text() -> None:
    d, analysis, out, record = _full()
    page = to_html(collect(analysis_id='<i>x</i>', record=record, digest=d, real=analysis, outcome=out, marked_png=PNG))
    assert "<b>dna</b>" not in page and "ornek &lt;b&gt;dna&lt;/b&gt;" in page
    assert "<i>x</i>" not in page and "&lt;i&gt;x&lt;/i&gt;" in page
    assert "<script" not in page and "<link" not in page and "@import" not in page
    assert not re.search(r'src="https?:', page)  # images are embedded, nothing is loaded from the internet
    assert "@media print" in page  # printable to PDF from the browser
    md = to_markdown(collect(analysis_id="md", record=record, real=analysis, outcome=out, marked_png=PNG))
    assert "<b>dna</b>" not in md and SYNTHETIC_BANNER in md and "yalnızca HTML raporda" in md


def test_calibration_status_without_ladder() -> None:
    d, analysis, out, record = _full()
    from dataclasses import replace
    no_ladder = replace(analysis, calibration=None, ladder=None,
                        calibration_note="Merdiven seçilmedi: kalibrasyon pasif, bp tahmini yapılmaz.")
    page = to_html(collect(analysis_id="k", real=no_ladder))
    assert "Kalibrasyon yapılmadı: Merdiven seçilmedi" in page


def test_report_cover_page_yes_no_and_ladder_written_once() -> None:
    """arayuz-siyah (report only, white page): cover on its own printed page, Evet/Hayır instead of True/False, the
    ladder name once above the band table, and a figure kept with its heading."""
    import numpy as np

    from digesttwin.compare.report import _fmt

    assert _fmt(True) == "Evet" and _fmt(False) == "Hayır" and _fmt(np.bool_(True)) == "Evet"
    page = to_html(collect(analysis_id="t"))
    assert '<div class="cover-page">' in page and "break-after:page" in page
    assert "background:#0b0914" not in page and "#0b0914" not in page  # no dark theme in the report
