"""Downloadable analysis report (HTML and Markdown), offline and escaped.

Every value that can come from the user (sequence names, file names, lane
names, rule texts) is escaped with html.escape, in HTML and in Markdown. The
HTML file has inline CSS only: no script, no external font, CSS or image; the
gel images are embedded as base64 PNG data (the file opens offline and can be
printed to PDF from the browser). A step that was not run says "Bu adım çalıştırılmadı"; no number is invented.
The user's notes are escaped like every other text (never read as HTML).
"""

from __future__ import annotations

import base64
import html
import re
from collections.abc import Sequence
from dataclasses import dataclass, field
from datetime import datetime

import numpy as np

from digesttwin import __version__
from digesttwin.compare.comparison import STATUS_EXTRA, STATUS_MATCHED, STATUS_MISSING, Outcome
from digesttwin.compare.expert import LEVEL_LOWER, NONE_FIRED
from digesttwin.image.calibration import METHOD_SOUTHERN, SOUTHERN_NOTE
from digesttwin.compare.fuzzy import SCALE_FORMULA, SCORE_NOTE, set_label
from digesttwin.gel.virtual_gel import GelResult
from digesttwin.gel.virtual_gel import LIMITATION_NOTE as GEL_LIMITATION
from digesttwin.image.analysis import RealGelAnalysis
from digesttwin.models import DigestResult, SequenceRecord
from digesttwin.sequence_io import sequence_stats

MISSING = "Bu adım çalıştırılmadı"
AUTHORS = ("Merve Sude Kaya", "Sümeyye Melek Yılmaz")
NO_NOTES = "Not yazılmadı."
SYNTHETIC_BANNER = "Sentetik örnek, gerçek deney değildir."
STATUS_CLASS = {STATUS_MATCHED: "st-ok", STATUS_MISSING: "st-missing", STATUS_EXTRA: "st-extra"}  # colour + text
EXPERT_NOTE = "Olası açıklamalardır; kesin tanı değildir."
NO_DIFFERENCE = "Belirgin bir fark bulunmadı; açıklama gerekmiyor."
# shown instead of the rule engine's NONE_FIRED (a difference exists, but no rule explains it); wording only
NO_KNOWN_CAUSE = "Bilinen bir neden bulunamadı. DNA'yı ve enzimi kontrol edin."
# the same, when at least one band matched (only the rest differs); wording only
NO_KNOWN_CAUSE_PARTIAL = ("Kalan fark için bilinen bir neden bulunamadı. Bant soluk kalmış olabilir; jeli gözle "
                          "kontrol edin.")
TECHNICAL = "Teknik ayrıntılar"
LIMITATIONS = (
    "Kesim simülasyonu: metilasyon, yıldız aktivitesi, kısmi kesim ve tampon uyumu modellenmez.",
    GEL_LIMITATION,
    "Gerçek jel analizi: bp tahmini yalnızca merdiven kalibrasyon aralığında verilir; yoğunluk göreli bir ölçüdür.",
    "Fitness ağırlıkları, bulanık üyelik aralıkları ve kurallar ayarlanabilir model tercihleridir; doğrulanmış eşik değildir.",
    SCORE_NOTE,
    "Uzman sistem açıklamaları olası açıklamalardır, kesin neden değildir.",
)
SOURCES = ("Enzim tanıma dizileri ve kesim konumları: Biopython Bio.Restriction (REBASE tabanlı).",)
METHODS = (
    "DNA ve enzim analizi: tanıma dizileri ve kesim konumları Biopython Bio.Restriction ile bulunur; aynı noktayı kesen "
    "enzimler tek kesim sayılır. Doğrusal DNA'da n kesim n+1, halkasal DNA'da n parça verir; parçaların toplamı DNA "
    "uzunluğuna eşittir.",
    "Enzim önerisi: uygunluk puanı = Σ wᵢ·cᵢ / Σ wᵢ (parça sayısı, ayrışma, enzim sayısı, boy aralığı; 0–1). DEAP "
    "genetik algoritması, aynı bütçeli rastgele arama ve küçük uzayda tam arama birlikte çalışır.",
    "Sanal jel: göç mesafesi d = a − b·log10(bp); birlikte göç eden parçalar tek bant çizilir.",
    "Gerçek jel analizi: ön işleme, şerit ve bant tespiti (varsayılan: DigestTwin U-Net modeli), merdiven bantlarıyla "
    "log10(bp) ~ y kalibrasyonu; bp yalnızca kalibrasyon aralığında tahmin edilir.",
    "Karşılaştırma: beklenen ve gözlenen bantlar Macar algoritmasıyla eşleştirilir (±%10 boy toleransı); Mamdani bulanık "
    "çıkarımı 0–100 uyum puanı verir; kural tabanı farkların olası nedenlerini gösterir.",
)
CONFIG_NOTE = ("Ayarlar: config/fitness.yaml, config/gel.yaml, config/image.yaml, config/fuzzy.yaml, config/expert_rules.yaml "
               "(her dosyanın 'source' alanı).")


def expert_message(outcome: Outcome) -> str | None:
    """Message above the expert explanations: no rule fired and no missing or extra band -> NO_DIFFERENCE; no rule
    fired although bands differ -> NO_KNOWN_CAUSE_PARTIAL when at least one band matched, otherwise NO_KNOWN_CAUSE
    (plain wording of the rule engine's NONE_FIRED). Screen and report use this same text."""
    ex, m = outcome.expert, outcome.match
    if ex is None:
        return None
    if not ex.explanations and m is not None and not m.missing and not m.extra:
        return NO_DIFFERENCE
    if ex.message == NONE_FIRED:
        return NO_KNOWN_CAUSE_PARTIAL if m is not None and m.pairs else NO_KNOWN_CAUSE
    return ex.message


LITERATURE_LABEL = "literatür (yayımlanmış makale)"


@dataclass(frozen=True)
class Provenance:
    """Where an example experiment's data comes from (display only; no result changes).

    Given only by the example experiments of the start page; a user's own files keep the plain labels.
    ``image_label`` / ``dna_label`` replace the shown data labels ("etiketsiz (kullanıcı görüntüsü)",
    "kullanıcı girdisi"); ``sources`` and ``notes`` are listed under "Veri kaynağı"."""

    image_label: str | None = None
    dna_label: str | None = None
    dna_name: str | None = None  # shown DNA name (e.g. "pBAD24 (X81837.1)" instead of the FASTA header's first word)
    sources: tuple[str, ...] = ()
    notes: tuple[str, ...] = ()


@dataclass(frozen=True)
class Section:
    title: str
    paragraphs: tuple[str, ...] = ()
    table: tuple[tuple[str, ...], tuple[tuple[object, ...], ...]] | None = None  # (headers, rows)
    image: bytes | None = None  # PNG, embedded in the HTML report only
    image_caption: str = ""

    @property
    def empty(self) -> bool:
        return not self.paragraphs and self.table is None and self.image is None


@dataclass(frozen=True)
class Report:
    analysis_id: str
    created: str
    sections: tuple[Section, ...] = field(default_factory=tuple)
    synthetic: bool = False  # observed data (or the DNA) is synthetic: banner at the top
    summary: tuple[tuple[str, str], ...] = ()  # short "Özet" card at the top: (label, value)


def _fmt(value: object) -> str:
    if value is None:
        return "—"
    if isinstance(value, (bool, np.bool_)):
        return "Evet" if value else "Hayır"
    if isinstance(value, float):
        return "—" if value != value else f"{value:.4g}"  # NaN -> dash
    return str(value)


def collect(*, analysis_id: str, created: datetime | None = None, record: SequenceRecord | None = None,
            circular: bool | None = None, digest: DigestResult | None = None, ga=None, gel: GelResult | None = None,
            real: RealGelAnalysis | None = None, outcome: Outcome | None = None,
            parameters: dict[str, object] | None = None, gel_png: bytes | None = None,
            marked_png: bytes | None = None, marked_tinted: bool = False,
            technical: dict[str, object] | None = None, provenance: Provenance | None = None,
            map_png: bytes | None = None, ga_components: tuple[tuple[str, ...], tuple[tuple[object, ...], ...]] | None = None,
            ga_history_png: bytes | None = None, search_summary: str | None = None, original_png: bytes | None = None,
            processed_png: bytes | None = None, mask_png: bytes | None = None, calibration_png: bytes | None = None,
            notes: str | None = None) -> Report:
    """Report of the results in the session only; a step that was not run gives an empty section (MISSING).

    ``gel_png`` (virtual gel) and ``marked_png`` (marked real gel; ``marked_tinted``: the model's band mask is
    drawn on it) are images already drawn by the app. ``technical`` (e.g. YAML sources) goes to the last section,
    "Teknik ayrıntılar", together with the raw centroid and the rule codes.

    The other images (restriction map, generation chart, original and processed gel, model mask, calibration chart)
    and the GA score card (``ga_components``: headers, rows) are drawn by the app too. ``notes`` is the user's free
    text: shown as it is, one paragraph per line, escaped like everything else. The band table is the analysis'
    own table (the same as on the Module 04 screen).
    """
    tech: list[str] = []
    s: list[Section] = []
    prov = provenance or Provenance()
    dna_label = prov.dna_label or (record.source_label if record is not None else "")
    dna_name = prov.dna_name or (record.name if record is not None else "")
    image_label = prov.image_label or (real.data_label if real is not None else "")
    when = (created or datetime.now()).strftime("%Y-%m-%d %H:%M:%S")
    s.append(Section("Analiz kimliği ve tarihi", (f"Analiz kimliği: {analysis_id}", f"Tarih: {when}")))
    s.append(Section("Uygulama sürümü", (f"DigestTwin {__version__}",)))
    s.append(Section("DNA bilgisi", () if record is None else (
        f"Ad: {dna_name}", f"Uzunluk: {len(record.sequence)} bp", f"Kaynak etiketi: {dna_label}",
        f"Topoloji: {'halkasal' if circular else 'doğrusal'}", f"GC oranı: %{sequence_stats(record.sequence).gc_percent:.1f}")))
    s.append(Section("Restriksiyon haritası", () if digest is None else (
        f"{len(digest.cut_sites)} kesim, {len(digest.fragments)} parça.",), image=map_png if digest is not None else None,
        image_caption="Restriksiyon haritası (Modül 01): kesim noktaları"))
    enz = list(outcome.enzymes) if outcome else (list(digest.enzymes) if digest else [])
    s.append(Section("Enzimler", (", ".join(enz),) if enz else ()))
    s.append(Section("Kesimler", table=None if digest is None or not digest.cut_sites else (
        ("Kesimden önceki son baz (1 tabanlı)", "Enzim(ler)"),
        tuple((c.position, ", ".join(c.enzymes)) for c in digest.cut_sites))))
    s.append(Section("Teorik parçalar (Modül 01)", (", ".join(f"{f} bp" for f in digest.fragment_lengths),)
                     if digest is not None and digest.fragments else ()))
    if ga is not None:
        best = ga.ga.best
        s.append(Section("GA sonucu", (f"Önerilen kombinasyon: {' + '.join(best.combo)}",
                                       f"Uygunluk puanı (fitness, 0–1): {best.total:.4f}",
                                       f"Parçalar: {', '.join(map(str, best.fragments))} bp",
                                       *((search_summary,) if search_summary else ()))))
        s.append(Section("Puan karnesi", table=ga_components))
        s.append(Section("Yöntem karşılaştırması", (ga.exhaustive_note,) if ga.optimum is None else (),
                         table=(tuple(ga.table.columns), tuple(tuple(r) for r in ga.table.itertuples(index=False)))))
        s.append(Section("Nesil grafiği", (f"GA, seed {ga.ga.seed}: her nesildeki en iyi ve ortalama uygunluk puanı.",),
                         image=ga_history_png, image_caption="Nesil – uygunluk puanı (Modül 02)"))
    else:
        s += [Section("GA sonucu"), Section("Puan karnesi"), Section("Yöntem karşılaştırması"), Section("Nesil grafiği")]
    s.append(Section("Sanal jel", () if gel is None else (
        f"Ölçek: {gel.scale.source}", "Şeritler: " + "; ".join(f"{lay.lane.name} ({len(lay.bands)} bant)" for lay in gel.layouts),
        GEL_LIMITATION), image=gel_png if gel is not None else None, image_caption="Sanal jel (Modül 03; teorik simülasyon)"))
    s.append(Section("Orijinal görüntü", () if real is None or original_png is not None else (f"Görüntü: {real.image_name}",),
                     image=original_png if real is not None else None, image_caption="Yüklenen jel fotoğrafı"))
    s.append(Section("İşlenmiş görüntü", () if real is None or processed_png is not None else (
        f"Ters çevirme: {real.processed.invert_reason}",), image=processed_png if real is not None else None,
        image_caption="Ön işlemeden sonra (gri tonlama, gürültü azaltma, kontrast)"))
    s.append(Section("Gerçek jel analizi", () if real is None else (
        f"Görüntü: {real.image_name} (SHA-256 {real.image_sha[:16]}…)", f"Veri etiketi: {image_label}",
        f"Şerit sayısı: {len(real.lanes)}, bant sayısı: {len(real.bands)} (manuel: {sum(b.manual for b in real.bands)})",
        f"Şerit ve bant tespiti: {real.band_method}",
        f"Ters çevirme: {real.processed.invert_reason}"), image=marked_png if real is not None else None,
        image_caption="İşaretli jel (Modül 04): şeritler ve bulunan bantlar"
                      + ("; kırmızı: modelin bant maskesi" if marked_tinted else "")))
    s.append(Section("Yapay zekânın gördüğü", () if real is None else (
        ("Modelin bant olarak işaretlediği pikseller.",) if mask_png is not None
        else (f"Model maskesi yok (bant tespiti: {real.band_method}).",)),
        image=mask_png if real is not None else None, image_caption="DigestTwin U-Net bant maskesi"))
    band_table = real.table() if real is not None else None
    ladder_line: tuple[str, ...] = ()
    if band_table is not None and "Merdiven" in band_table.columns:  # the same name on every row: written once
        names = [n for n in dict.fromkeys(band_table["Merdiven"]) if n]
        ladder_line = (f"Merdiven: {', '.join(map(str, names))}",) if names else ()
        band_table = band_table.drop(columns=["Merdiven"])
    s.append(Section("Bant tablosu", table=None if band_table is None else (
        tuple(band_table.columns), tuple(tuple(r) for r in band_table.itertuples(index=False))),
        paragraphs=("Bant yok.",) if band_table is not None and band_table.empty else ladder_line))
    cal = real.calibration if real is not None else None
    s.append(Section("Kalibrasyon", (() if real is None else (f"Kalibrasyon yapılmadı: {real.calibration_note}",))
                     if cal is None else (
        f"Merdiven: {cal.ladder_name}",
        f"Yöntem: {cal.label}" + ("" if cal.method == METHOD_SOUTHERN else ", log10(bp) ~ y"),
        *((SOUTHERN_NOTE,) if cal.method == METHOD_SOUTHERN else ()),
        f"{cal.r2_text}; LOO % bp hatası: ortalama {cal.loo_mean_pct:.2f}, en büyük {cal.loo_max_pct:.2f}"
        + (f"; LOO'da tahmin yok (uyum kararsız): {cal.loo_failed} bant" if cal.loo_failed else ""),
        f"Kalibrasyon aralığı: {cal.bp_range[0]}–{cal.bp_range[1]} bp"),
        image=calibration_png if cal is not None else None, image_caption="Kalibrasyon grafiği: merdiven bantları ve uyum"))
    # comparison: expected fragments, score, matching, possible causes
    s.append(Section("Beklenen parçalar (karşılaştırmada kullanılan)", () if outcome is None else (
        f"Kaynak: {outcome.expected_source} ({', '.join(outcome.enzymes)})",
        ", ".join(f"{f} bp" for f in outcome.fragments) or "parça yok")))
    if outcome is not None:
        f = outcome.fuzzy
        lines = [SCORE_NOTE]
        cov = outcome.coverage
        if cov is not None:
            lines.append(f"Kapsama: {outcome.match.comparable_expected}/{outcome.total_expected} beklenen bant karşılaştırılabilir "
                         f"({cov:.0%}; eşik {outcome.min_coverage:.0%})")
        if outcome.coverage_warning:
            lines.append(outcome.coverage_warning)
        if f.score is None:
            lines.append(f.reason or "Puan hesaplanamadı.")
        else:
            lines += [f"Uyum puanı: {f.score:.1f} / 100 ({f.category})",
                      f"Basit eşik puanı (ablasyon karşılaştırması): {_fmt(outcome.simple_score)}"]
            lines += [n for n in (f.inputs.notes if f.inputs else ())]
            tech += [f"Ham ağırlık merkezi: {f.raw_score:.2f}; yeniden ölçekleme: {SCALE_FORMULA}",
                     "Tetiklenen bulanık kurallar (kod, derece → çıktı kümesi): "
                     + ", ".join(f"{rid} ({deg:.2f} → {set_label(out)})" for rid, deg, out in f.fired)]
        s.append(Section("Uyum puanı", tuple(lines)))
    else:
        s.append(Section("Uyum puanı"))
    if outcome is not None and outcome.match is not None:
        table = outcome.table()
        s.append(Section("Beklenen–gözlenen tablosu", (f"Beklenen kaynak: {outcome.expected_source}; gözlenen şerit: {outcome.lane_name}; "
                                                       f"tolerans ±{outcome.tolerance_pct:g} %",),
                         (tuple(table.columns), tuple(tuple(r) for r in table.itertuples(index=False)))))
        m = outcome.match
        s.append(Section("Eşleşme", (f"Eşleşen: {len(m.pairs)}, eksik: {len(m.missing)}, fazla: {len(m.extra)}, "
                                     f"karşılaştırma dışı: {len(m.excluded_expected) + len(m.excluded_observed)}",
                                     f"Eşleşme oranı: {_fmt(m.match_ratio)}; ortalama mutlak % hata: {_fmt(m.mean_abs_error_pct)}")))
    else:
        s.append(Section("Beklenen–gözlenen tablosu"))
        s.append(Section("Eşleşme"))
    if outcome is None:
        s.append(Section("Uzman sistem açıklamaları"))
    else:
        ex = outcome.expert
        if ex is None:
            s.append(Section("Uzman sistem açıklamaları", ("Uzman sistem çalıştırılmadı (veri yetersiz).",)))
        else:
            head = (f"DNA kaynağı (01): {outcome.dna_source_label}",)
            message = expert_message(outcome)
            # rule codes (K1, K4b, ...) are listed in "Teknik ayrıntılar"; the explanations show the rule names
            findings = tuple(
                f"{fd.rule.name}{' (' + fd.rule.kind + ')' if fd.rule.kind else ''}"
                f"{' — DAHA DÜŞÜK OLASILIK (' + fd.note + ')' if fd.level == LEVEL_LOWER else ''} — Olası açıklama: "
                f"{fd.rule.explanation} (Gözlem: {fd.evidence}; sınırlılık: {fd.rule.limitation}; kaynak: {fd.rule.source})"
                for fd in ex.explanations)
            low_notes = tuple(f"Not (düşük öncelik, {fd.rule.name}): {fd.note} Kaynak: {fd.rule.source}" for fd in ex.notes)
            info = tuple(f"Bilgi notu ({fd.rule.name}): {fd.evidence} Sınırlılık: {fd.rule.limitation} "
                         f"Kaynak: {fd.rule.source}" for fd in ex.info)
            s.append(Section("Uzman sistem açıklamaları",
                             (EXPERT_NOTE,) + head + ((message,) if message else ()) + findings + low_notes + info))
            codes = ([f"{fd.rule.id} — {fd.rule.name} ({'daha düşük olasılık' if fd.level == LEVEL_LOWER else 'açıklama'})"
                      for fd in ex.explanations]
                     + [f"{fd.rule.id} — {fd.rule.name} (düşük öncelikli not)" for fd in ex.notes]
                     + [f"{fd.rule.id} — {fd.rule.name} (bilgi notu)" for fd in ex.info])
            if codes:
                tech.append("Uzman sistem kural kodları (config/expert_rules.yaml): " + "; ".join(codes))
            if ex.inactive:
                tech.append("Pasif kurallar (kaynak bekleniyor): " + "; ".join(f"{rid} — {why}" for rid, why in ex.inactive))
    note_lines = tuple(line for line in (notes or "").splitlines() if line.strip())
    s.append(Section("Notlar", note_lines or (NO_NOTES,)))
    s.append(Section("Yöntemler", METHODS))
    s.append(Section("Sınırlılıklar", LIMITATIONS))
    data = []
    if record is not None:
        data.append(f"DNA: {dna_label}")
    if outcome is not None:
        data.append(f"DNA kaynağı (01): {outcome.dna_source_label}")
    if real is not None:
        data.append(f"Jel görüntüsü: {image_label} ({real.image_name})")
    data += [*prov.sources, *prov.notes]
    s.append(Section("Veri kaynağı", tuple(data)))
    s.append(Section("Parametreler", tuple(f"{k}: {v}" for k, v in (parameters or {}).items())))
    s.append(Section("Kaynaklar", SOURCES))
    tech += [f"{k}: {v}" for k, v in (technical or {}).items()]
    tech.append(CONFIG_NOTE)
    s.append(Section(TECHNICAL, tuple(tech)))
    synthetic = bool((real is not None and real.data_label == "sentetik")
                     or (record is not None and "sentetik" in record.source_label.lower()))
    return Report(analysis_id, when, tuple(s), synthetic, _summary(record, circular, enz, outcome, dna_name))


def _summary(record: SequenceRecord | None, circular: bool | None, enzymes: list[str],
             outcome: Outcome | None, dna_name: str = "") -> tuple[tuple[str, str], ...]:
    """Short summary card: DNA, enzymes, score with its category, matched/missing/extra counts."""
    dna = MISSING if record is None else (f"{dna_name or record.name} ({len(record.sequence)} bp, "
                                          f"{'halkasal' if circular else 'doğrusal'})")
    if outcome is None:
        score = MISSING
    elif outcome.fuzzy.score is None:
        score = outcome.fuzzy.reason or "Puan hesaplanamadı."
    else:
        score = f"{outcome.fuzzy.score:.1f} / 100 — {outcome.fuzzy.category}"
    m = outcome.match if outcome is not None else None
    counts = MISSING if m is None else f"{len(m.pairs)} eşleşen, {len(m.missing)} eksik, {len(m.extra)} fazla"
    return (("DNA", dna), ("Enzimler", ", ".join(enzymes) or MISSING), ("Uyum puanı ve değerlendirme", score),
            ("Bantlar", counts))


def _md(text: object) -> str:
    return html.escape(_fmt(text), quote=False).replace("|", "\\|").replace("\n", " ")


def to_markdown(report: Report) -> str:
    out = ["# DigestTwin analiz raporu", "", f"{_md(report.created)} · {_md(' · '.join(AUTHORS))}", ""]
    if report.synthetic:
        out += [f"**{_md(SYNTHETIC_BANNER)}**", ""]
    out += [f"_{_md(SCORE_NOTE)}_", ""]
    if report.summary:
        out += ["## Özet", ""] + [f"- **{_md(k)}:** {_md(v)}" for k, v in report.summary] + [""]
    for sec in report.sections:
        out += [f"## {_md(sec.title)}", ""]
        if sec.empty:
            out += [MISSING, ""]
            continue
        out += [_md(p) + "  " for p in sec.paragraphs]
        if sec.image is not None:
            out.append(f"_Görüntü: {_md(sec.image_caption)} (yalnızca HTML raporda)._  ")
        if sec.table is not None:
            headers, rows = sec.table
            out += ["", "| " + " | ".join(_md(h) for h in headers) + " |", "|" + "---|" * len(headers)]
            out += ["| " + " | ".join(_md(v) for v in row) + " |" for row in rows]
        out.append("")
    return "\n".join(out)


_CSS = ("body{font-family:'Segoe UI',Arial,sans-serif;max-width:980px;margin:2em auto;padding:0 1.2em;color:#17243c;"
        "line-height:1.45}h1{font-size:1.7em;color:#4b3bc8;margin-bottom:.2em}.meta{color:#55627a}"
        "h2{font-size:1.2em;border-bottom:2px solid #e1e7f4;margin-top:1.6em;padding-bottom:.2em;break-after:avoid}"
        "table{border-collapse:collapse;margin:.4em 0}td,th{border:1px solid #d6deee;padding:3px 8px;font-size:.9em}"
        "th{background:#f3f6fc}.note{background:#fff4e0;padding:8px 10px;border-radius:6px}"
        ".synthetic{background:#fdecea;color:#8a1c12;font-weight:700;padding:10px 12px;border-radius:6px;font-size:1.1em}"
        ".missing{color:#55627a;font-style:italic}figure{margin:.6em 0}img{max-width:100%;border:1px solid #d6deee}"
        "figcaption{color:#55627a;font-size:.9em}.st-ok{background:#dff3e4}.st-missing{background:#fbe0e0}"
        ".st-extra{background:#ffe9d2}.hint{color:#55627a;font-size:.9em}"
        ".summary{border:2px solid #c9c1f5;background:#f6f4ff;border-radius:10px;padding:.4em 1.1em .8em;margin:1em 0}"
        ".summary h2{border:none;margin-top:.4em}.summary table{width:100%}.summary th{width:30%;text-align:left}"
        ".summary td,.summary th{border:none;border-bottom:1px solid #e1dcfb;font-size:1em;background:none}"
        ".technical{color:#55627a;font-size:.92em}"
        ".cover{border-bottom:3px solid #4b3bc8;padding-bottom:.6em;margin-bottom:1em}.cover h1{font-size:2.2em;margin:0}"
        ".subtitle{font-size:1.2em;margin:.1em 0 .4em}.authors{font-weight:600}"
        ".cover-page{margin-bottom:2em}.keep{break-inside:avoid;page-break-inside:avoid}"
        "@media print{body{margin:0;max-width:none}.hint{display:none}h2,figure,table{break-inside:avoid}"
        ".cover-page{break-after:page;page-break-after:always;min-height:85vh;display:flex;flex-direction:column;"
        "justify-content:center}.cover{border-bottom-width:4px}}")


URL_RE = re.compile(r"https?://[^\s<>()\"']+[^\s<>()\"'.,;]")


def _linked(escaped: str) -> str:
    """Wrap http(s) URLs of already-escaped text in links (only http/https; text stays escaped)."""
    return URL_RE.sub(lambda m: f'<a href="{m.group(0)}">{m.group(0)}</a>', escaped)


def to_html(report: Report) -> str:
    e = lambda v: html.escape(_fmt(v))  # noqa: E731
    parts = ["<!DOCTYPE html>", '<html lang="tr"><head><meta charset="utf-8">', "<title>DigestTwin analiz raporu</title>",
             f"<style>{_CSS}</style></head><body>",
             '<div class="cover-page"><header class="cover"><h1>DigestTwin</h1><p class="subtitle">Analiz raporu</p>',
             f'<p class="meta">Tarih: {e(report.created)} · Analiz kimliği {e(report.analysis_id)}</p>',
             f'<p class="authors">{" · ".join(e(a) for a in AUTHORS)}</p></header>',
             '<p class="hint">PDF için tarayıcıda Yazdır → "PDF olarak kaydet" seçin. Dosya internetsiz açılır.</p>']
    if report.synthetic:
        parts.append(f'<p class="synthetic">{e(SYNTHETIC_BANNER)}</p>')
    parts.append(f'<p class="note">{e(SCORE_NOTE)}</p></div>')  # end of the cover page (print: a page of its own)
    if report.summary:
        parts.append('<div class="summary"><h2>Özet</h2><table>'
                     + "".join(f"<tr><th>{e(k)}</th><td>{e(v)}</td></tr>" for k, v in report.summary) + "</table></div>")
    for sec in report.sections:
        keep = sec.image is not None and not sec.empty  # heading, text and figure on the same printed page
        if keep:
            parts.append('<div class="keep">')
        parts.append(f"<h2>{e(sec.title)}</h2>" if sec.title != TECHNICAL else f'<h2 class="technical">{e(sec.title)}</h2>')
        if sec.empty:
            parts.append(f'<p class="missing">{MISSING}</p>')
            continue
        parts += [f"<p>{_linked(e(p))}</p>" for p in sec.paragraphs]
        if sec.image is not None:
            data = base64.b64encode(sec.image).decode("ascii")
            parts.append(f'<figure><img alt="{e(sec.image_caption)}" src="data:image/png;base64,{data}">'
                         f"<figcaption>{e(sec.image_caption)}</figcaption></figure>")
        if keep:
            parts.append("</div>")
        if sec.table is not None:
            headers, rows = sec.table
            parts.append("<table><tr>" + "".join(f"<th>{e(h)}</th>" for h in headers) + "</tr>")
            status = headers.index("Durum") if "Durum" in headers else None  # matching table: colour + text
            parts += ["<tr" + (f' class="{STATUS_CLASS[row[status]]}"' if status is not None and row[status] in STATUS_CLASS
                               else "") + ">"
                      + "".join(f"<td>{e(v)}</td>" for v in row) + "</tr>" for row in rows]
            parts.append("</table>")
    parts.append("</body></html>")
    return "\n".join(parts)


def section_titles(report: Report) -> Sequence[str]:
    return [s.title for s in report.sections]
