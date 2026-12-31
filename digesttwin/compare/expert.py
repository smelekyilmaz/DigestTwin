"""Rule-based expert system: "possible explanations" for expected–observed differences.

Rules live in config/expert_rules.yaml. A condition names one of the fixed
condition functions in CONDITIONS plus parameters; there is no eval/exec and
an unknown function name only disables the rule. A rule is active only when
its source and explanation are filled and not TODO. Explanation texts come
from the rule file (written from sources by the DigestTwin team); this module never writes
biological explanations itself, it only reports the observation (evidence)
that made a condition true.

Presentation, also from the rule file:
* ``dna_kaynagi``: per DNA source class (bakteri / okaryotik / bilinmiyor) the
  rule is shown in full ("tam"), as a one-line low-priority note ("not", text
  ``not_metni``) or not at all ("gizli"). Default: "tam".
* ``oncelikli_oldugu``: when this rule fires for a band (a missing band, or an
  extra band for K1's adjacent-sum condition), the listed rules are shown for
  the same band later, as "daha düşük olasılık".
* ``gosterim: bilgi``: an information note, not an explanation of a mismatch
  (e.g. an expected band that is two merged fragments).
"""

from __future__ import annotations

import math
from collections.abc import Callable, Mapping
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import yaml

from digesttwin.compare.matching import ExpectedBand, MatchResult, ObservedBand, within_tolerance
from digesttwin.enzymes import resolve_enzyme
from digesttwin.exceptions import ConfigError, DigestTwinError
from digesttwin.image.calibration import Calibration
from digesttwin.methylation import (
    CPG,
    DAM,
    DCM,
    MOTIF_TEXT,
    is_sensitive,
    overlapping_motifs,
    sensitivity_class,
    site_start,
)
from digesttwin.models import DNA_SOURCE_UNKNOWN, CutSite, DigestResult, dna_source_class

DEFAULT_RULES = Path(__file__).resolve().parents[2] / "config" / "expert_rules.yaml"
DEFAULT_GEL = Path(__file__).resolve().parents[2] / "config" / "gel.yaml"
WAITING = "Kural tabanı bekleniyor (ekip)"
NONE_FIRED = "Hiçbir kural tetiklenmedi."
SHOW_FULL = "tam"
SHOW_NOTE = "not"
SHOW_HIDDEN = "gizli"
LEVEL_FULL = "olası açıklama"
LEVEL_LOWER = "daha düşük olasılık"
LEVEL_NOTE = "düşük öncelikli not"
LEVEL_INFO = "bilgi notu"
DISPLAY_INFO = "bilgi"


@dataclass(frozen=True)
class Context:
    match: MatchResult
    calibration: Calibration | None
    sequence: str | None = None  # DNA of the expected source (needed by the methylation rule)
    circular: bool = False
    digest: DigestResult | None = None  # digest behind the expected fragments (cut sites of each fragment)
    methylation: Mapping[str, Mapping[str, str]] = field(default_factory=dict)  # enzyme -> {dam, dcm, cpg}
    dna_source: str = DNA_SOURCE_UNKNOWN  # Module 01 choice (models.DNA_SOURCE_*)

    @property
    def expected_all(self) -> list[ExpectedBand]:
        m = self.match
        return [p.expected for p in m.pairs] + list(m.missing) + list(m.excluded_expected)

    @property
    def observed_all(self) -> list[ObservedBand]:
        m = self.match
        return [p.observed for p in m.pairs] + list(m.extra) + list(m.excluded_observed)

    def cuts_of_band(self, band: ExpectedBand) -> list[CutSite]:
        """Cut sites at the ends of the fragments that make up an expected band (all fragments of that length)."""
        d = self.digest
        if d is None:
            return []
        by_pos = {c.position: c for c in d.cut_sites}
        out: dict[int, CutSite] = {}
        for frag in d.fragments:
            if frag.length not in band.members:
                continue
            left = frag.start - 1 if frag.start > 1 else (d.sequence_length if d.circular else 0)
            for pos in (left, frag.end):
                if pos in by_pos:
                    out[pos] = by_pos[pos]
        return [out[k] for k in sorted(out)]


@dataclass(frozen=True)
class Evidence:
    """Observation behind a fired condition, split per missing band where that matters (band bp or None)."""

    parts: tuple[tuple[float | None, str], ...]
    # optional: text for a subset of the bands (used when a higher-priority rule takes some of them), so that the
    # text of the whole set stays exactly as the condition wrote it
    render: Callable[[tuple[float | None, ...]], str] | None = field(default=None, compare=False)

    @property
    def text(self) -> str:
        return self.text_for(tuple(b for b, _ in self.parts))

    def text_for(self, bands: tuple[float | None, ...]) -> str:
        if self.render is not None:
            return self.render(bands)
        return "; ".join(dict.fromkeys(t for b, t in self.parts if b in bands))


ConditionFn = Callable[[Context, Mapping[str, Any]], "str | Evidence | None"]  # evidence when the condition holds


def _bp(x: float) -> str:
    return f"{x:,.0f}".replace(",", " ")


def missing_bands(ctx: Context, p: Mapping[str, Any]) -> str | None:
    n = len(ctx.match.missing)
    if n >= int(p.get("en_az", 1)):
        return f"{n} beklenen bant gözlenmedi: " + ", ".join(_bp(e.bp) for e in ctx.match.missing) + " bp"
    return None


def extra_bands(ctx: Context, p: Mapping[str, Any]) -> str | None:
    n = len(ctx.match.extra)
    if n >= int(p.get("en_az", 1)):
        return f"{n} beklenmeyen bant gözlendi: " + ", ".join(_bp(o.bp or 0) for o in ctx.match.extra) + " bp"
    return None


def _extra_where(ctx: Context, where: str) -> tuple[list[ObservedBand], float, float] | None:
    expected = [e.bp for e in ctx.expected_all]
    if not expected or not ctx.match.extra:
        return None
    lo, hi = min(expected), max(expected)
    test = {"arasinda": lambda b: lo < b < hi, "altinda": lambda b: b < lo, "ustunde": lambda b: b > hi}[where]
    hits = [o for o in ctx.match.extra if o.bp is not None and test(o.bp)]
    return (hits, lo, hi) if hits else None


def _between_text(bps: list[float], lo: float, hi: float) -> str:
    return (f"Beklenmeyen bant(lar) {', '.join(_bp(b) for b in bps)} bp, beklenen en küçük ({_bp(lo)} bp) ile "
            f"en büyük ({_bp(hi)} bp) bant arasında")


def extra_between(ctx: Context, p: Mapping[str, Any]) -> str | None:
    r = _extra_where(ctx, "arasinda")
    if r:
        hits, lo, hi = r
        return _between_text([o.bp for o in hits], lo, hi)  # type: ignore[misc]
    return None


def adjacent_pairs(digest: DigestResult) -> list[tuple[int, int]]:
    """Index pairs of fragments that are neighbours on the map: (i, i+1); on circular DNA also (last, first).

    Fragments are listed in map order (start position). A circular DNA with two fragments has one pair."""
    n = len(digest.fragments)
    pairs = [(i, i + 1) for i in range(n - 1)]
    if digest.circular and n >= 3:
        pairs.append((n - 1, 0))
    return pairs


def _sum_matches(ctx: Context, band_bp: float) -> list[tuple[int, int]]:
    """Adjacent fragment pairs whose summed length is within the matching tolerance of ``band_bp`` (closest first)."""
    d = ctx.digest
    frags = d.fragments  # type: ignore[union-attr]
    hits = [(a, b) for a, b in adjacent_pairs(d)  # type: ignore[arg-type]
            if within_tolerance(frags[a].length + frags[b].length, band_bp, ctx.match.tolerance_pct)]
    return sorted(hits, key=lambda ab: abs(band_bp - frags[ab[0]].length - frags[ab[1]].length))


def extra_between_or_adjacent_sum(ctx: Context, p: Mapping[str, Any]) -> Evidence | None:
    """K1: an extra band between the smallest and the largest expected band (as fazla_bant_arada), OR an extra band
    within the matching tolerance of the summed length of two fragments that are neighbours on the map.

    The second condition needs the fragment order (ctx.digest); without it only the first condition is used.
    Three or more fragments are not summed. Evidence parts are keyed by the extra band, so a rule listed in
    ``oncelikli_oldugu`` (K3) is shown for the same extra band as a lower-probability explanation."""
    expected = [e.bp for e in ctx.expected_all]
    extra = [o for o in ctx.match.extra if o.bp is not None]
    if not expected or not extra:
        return None
    lo, hi = min(expected), max(expected)
    phrase = str(p.get("toplam_metni") or "").strip()
    between = {o.bp for o in extra if lo < o.bp < hi}  # type: ignore[operator]
    sums: dict[float, list[tuple[int, int]]] = {}
    d = ctx.digest
    if d is not None and len(d.fragments) >= 2:
        for o in extra:
            hits = _sum_matches(ctx, o.bp)  # type: ignore[arg-type]
            if hits:
                sums[o.bp] = hits  # type: ignore[index]
    if not between and not sums:
        return None
    cuts = {c.position: c for c in d.cut_sites} if d is not None else {}

    def sum_text(bp: float) -> str:
        frags = d.fragments  # type: ignore[union-attr]
        items = []
        for a, b in sums[bp]:
            fa, fb = frags[a], frags[b]
            cut = cuts.get(fa.end)
            where = f" (aradaki kesim: {fa.end}. baz, {', '.join(cut.enzymes)})" if cut else ""
            items.append(f"{_bp(fa.length)} + {_bp(fb.length)} = {_bp(fa.length + fb.length)} bp{where}")
        return f"{_bp(bp)} bp ≈ " + " veya ".join(items) + (f"; {phrase}" if phrase else "")

    def render(bands: tuple[float | None, ...]) -> str:
        texts = []
        inside = [b for b in bands if b in between]
        if inside:
            texts.append(_between_text(inside, lo, hi))  # type: ignore[arg-type]
        texts += [sum_text(b) for b in bands if b in sums]  # type: ignore[arg-type]
        return "; ".join(texts)

    order = [o.bp for o in extra if o.bp in between or o.bp in sums]
    return Evidence(tuple((b, render((b,))) for b in order), render)


def extra_below_with_expected_seen(ctx: Context, p: Mapping[str, Any]) -> str | None:
    r = _extra_where(ctx, "altinda")
    ratio = ctx.match.match_ratio
    need = float(p.get("en_az_eslesme_orani", 0.8))
    if r and ratio is not None and ratio >= need:
        hits, lo, _ = r
        return (f"Beklenmeyen bant(lar) {', '.join(_bp(o.bp) for o in hits)} bp, beklenen en küçük banttan ({_bp(lo)} bp) "
                f"küçük; beklenen bantların {ratio:.0%}'i gözlendi (eşik {need:.0%})")
    return None


def extra_above(ctx: Context, p: Mapping[str, Any]) -> Evidence | None:
    """Condition unchanged; the evidence is keyed by extra band (text of the whole set as before), so K1 can take a band."""
    r = _extra_where(ctx, "ustunde")
    if r:
        hits, _, hi = r

        def render(bands: tuple[float | None, ...]) -> str:
            return f"Beklenmeyen bant(lar) {', '.join(_bp(b) for b in bands)} bp, beklenen en büyük banttan ({_bp(hi)} bp) büyük"  # type: ignore[arg-type]

        return Evidence(tuple((o.bp, render((o.bp,))) for o in hits), render)
    return None


def methylation_block(ctx: Context, p: Mapping[str, Any]) -> Evidence | None:
    """Missing band whose cut is made by a Dam/Dcm-sensitive enzyme whose site overlaps GATC / CC(A/T)GG in the sequence."""
    if not ctx.sequence or ctx.digest is None or not ctx.match.missing:
        return None
    kinds = [k for k in (p.get("turler") or (DAM, DCM)) if k in (DAM, DCM)]
    parts: list[tuple[float | None, str]] = []
    for band in ctx.match.missing:
        for cut in ctx.cuts_of_band(band):
            for enzyme in cut.enzymes:
                for kind in kinds:
                    if not is_sensitive(ctx.methylation.get(enzyme), kind):
                        continue  # not sensitive, or unknown (TODO) in the catalogue
                    try:
                        start = site_start(enzyme, cut.position, len(ctx.sequence), ctx.circular)
                        size = int(resolve_enzyme(enzyme).size)
                    except DigestTwinError:
                        continue
                    motifs = overlapping_motifs(ctx.sequence, ctx.circular, start, size, kind)
                    if motifs:
                        parts.append((band.bp, f"eksik {_bp(band.bp)} bp: {enzyme} kesimi (konum {cut.position}, tanıma "
                                      f"bölgesi {start}–{start + size - 1}) {MOTIF_TEXT[kind]} ile örtüşüyor (motif başı "
                                      f"{', '.join(map(str, motifs))}); {enzyme} {kind}: {ctx.methylation[enzyme][kind]} "
                                      f"({sensitivity_class(ctx.methylation.get(enzyme), kind)})"))
    return Evidence(tuple(parts)) if parts else None


def cpg_sensitive_missing(ctx: Context, p: Mapping[str, Any]) -> Evidence | None:
    if ctx.digest is None or not ctx.match.missing:
        return None
    parts: list[tuple[float | None, str]] = []
    for band in ctx.match.missing:
        for cut in ctx.cuts_of_band(band):
            for enzyme in cut.enzymes:
                if is_sensitive(ctx.methylation.get(enzyme), CPG):
                    parts.append((band.bp, f"eksik {_bp(band.bp)} bp: {enzyme} kesimi (konum {cut.position}); {enzyme} "
                                  f"CpG: {ctx.methylation[enzyme][CPG]} ({sensitivity_class(ctx.methylation.get(enzyme), CPG)})"))
    return Evidence(tuple(parts)) if parts else None


def uncut(ctx: Context, p: Mapping[str, Any]) -> str | None:
    """Exactly one observed band, at the uncut DNA length (within tolerance), although the digest should have given
    more than one fragment: at least 1 cut on linear DNA, at least 2 cuts on circular DNA.

    A circular DNA cut once gives a single linear fragment of the full length: one band at that length is then the
    expected result, not a sign of a failed digest (the rule does not fire)."""
    if ctx.digest is None or not ctx.digest.cut_sites:
        return None
    circular = bool(ctx.digest.circular)
    need = int(p.get("en_az_kesim_halkasal", 2) if circular else p.get("en_az_kesim_dogrusal", 1))
    if len(ctx.digest.cut_sites) < need:
        return None
    observed = ctx.observed_all
    if len(observed) != 1 or observed[0].bp is None:
        return None
    length = ctx.digest.sequence_length
    tol = float(p.get("tolerans_yuzde", ctx.match.tolerance_pct))
    err = abs(observed[0].bp - length) / length * 100.0
    if err <= tol:
        return (f"Şeritte tek bant ({_bp(observed[0].bp)} bp) kesilmemiş DNA boyuna ({_bp(length)} bp) yakın "
                f"(%{err:.1f} ≤ %{tol:g}); {len(ctx.digest.cut_sites)} kesim bekleniyordu")
    return None


def circular_extra(ctx: Context, p: Mapping[str, Any]) -> str | None:
    if not ctx.circular:
        return None
    n = len(ctx.match.extra)
    if n >= int(p.get("en_az", 1)):
        return f"DNA halkasal ve {n} beklenmeyen bant var: " + ", ".join(_bp(o.bp or 0) for o in ctx.match.extra) + " bp"
    return None


def systematic_deviation(ctx: Context, p: Mapping[str, Any]) -> str | None:
    """Most matched bands deviate in the same direction AND the median |% error| is above a threshold."""
    errors = [pair.error_pct for pair in ctx.match.pairs]
    if len(errors) < int(p.get("en_az_cift", 3)):
        return None
    share, limit = float(p.get("oran", 0.8)), float(p.get("en_az_medyan_yuzde", 5.0))
    up, down = sum(e > 0 for e in errors), sum(e < 0 for e in errors)
    same = max(up, down)
    abs_sorted = sorted(abs(e) for e in errors)
    k = len(abs_sorted)
    median = abs_sorted[k // 2] if k % 2 else (abs_sorted[k // 2 - 1] + abs_sorted[k // 2]) / 2
    if same / len(errors) >= share and median > limit:
        direction = "büyük" if up >= down else "küçük"
        return (f"{len(errors)} eşleşmenin {same} tanesinde gözlenen beklenenden {direction} (eşik %{share:.0%}); "
                f"medyan |% hata| %{median:.1f} > %{limit:g}")
    return None


def systematic_shift(ctx: Context, p: Mapping[str, Any]) -> str | None:
    """Older one-direction variant (kept for rule files that use it)."""
    errors = [pair.error_pct for pair in ctx.match.pairs]
    if len(errors) < int(p.get("en_az_cift", 3)):
        return None
    larger = str(p.get("yon", "buyuk")) == "buyuk"
    sign_ok = [e > 0 for e in errors] if larger else [e < 0 for e in errors]
    mean = sum(errors) / len(errors)
    if sum(sign_ok) / len(errors) >= float(p.get("oran", 0.8)) and (mean if larger else -mean) >= float(p.get("en_az_yuzde", 3.0)):
        return f"{len(errors)} eşleşmenin {sum(sign_ok)} tanesinde gözlenen {'büyük' if larger else 'küçük'}; ortalama hata {mean:+.1f} %"
    return None


def gel_comigration_threshold(path: Path = DEFAULT_GEL) -> float:
    try:
        data = yaml.safe_load(path.read_text(encoding="utf-8")) or {}
    except (OSError, yaml.YAMLError) as exc:
        raise ConfigError(f"gel.yaml okunamadı: {exc}") from exc
    for section in data.values():
        if isinstance(section, dict) and "comigration_log10_threshold" in section:
            return float(section["comigration_log10_threshold"])
    raise ConfigError("gel.yaml: comigration_log10_threshold yok.")


def merged_expected_band(ctx: Context, p: Mapping[str, Any]) -> Evidence | None:
    """Information: an expected band made of two or more fragments merged by the co-migration threshold."""
    parts: list[tuple[float | None, str]] = []
    for band in ctx.expected_all:
        if band.comigrating:
            sizes = [_bp(m) for m in band.members]
            joined = ", ".join(sizes[:-1]) + " ve " + sizes[-1]
            parts.append((None, f"Bu beklenen bant ({_bp(band.bp)} bp) {joined} bp'lik parçaların birleşmesidir; jelde tek "
                                "bant görünebilir (model varsayımı)."))
    return Evidence(tuple(parts)) if parts else None


def _threshold(raw: object, ctx: Context) -> float:
    if raw == "gel.yaml":
        return gel_comigration_threshold()
    if raw == "tolerans":  # log10 distance that corresponds to the matching tolerance (% bp)
        return math.log10(1.0 + ctx.match.tolerance_pct / 100.0)
    return float(raw)  # type: ignore[arg-type]


def missing_near_fragment(ctx: Context, p: Mapping[str, Any]) -> Evidence | None:
    """A missing expected band whose distance to another expected fragment is alt <= |Δlog10 bp| < ust.

    Defaults: alt = gel.yaml co-migration threshold (closer fragments are already one expected band),
    ust = log10(1 + matching tolerance %) (closer than what the matching can tell apart)."""
    lo, hi = _threshold(p.get("alt_esik", "gel.yaml"), ctx), _threshold(p.get("ust_esik", "tolerans"), ctx)
    parts: list[tuple[float | None, str]] = []
    for band in ctx.match.missing:
        others = [m for e in ctx.expected_all if e is not band for m in e.members]
        close = [m for m in others if lo <= abs(math.log10(band.bp) - math.log10(m)) < hi]
        if close:
            parts.append((band.bp, f"eksik {_bp(band.bp)} bp, beklenen {', '.join(_bp(m) for m in close)} bp parçasına yakın "
                          f"({lo:.3g} ≤ |Δlog10| < {hi:.3g})"))
    return Evidence(tuple(parts)) if parts else None


def comigration_candidate(ctx: Context, p: Mapping[str, Any]) -> str | None:
    """Older variant (kept for rule files that use it)."""
    gap = float(p.get("en_fazla_log10_fark", 0.05))
    bands = [pr.expected for pr in ctx.match.pairs] + list(ctx.match.missing)
    merged = [b for b in bands if b.comigrating]
    if merged:
        return "Birlikte göç eden beklenen parça grubu: " + "; ".join(" + ".join(map(str, b.members)) + " bp" for b in merged)
    if ctx.match.missing:
        sizes = sorted((b.bp for b in bands), reverse=True)
        close = [(a, b) for a, b in zip(sizes, sizes[1:]) if math.log10(a) - math.log10(b) < gap]
        if close:
            return "Eksik bant var ve yakın boylu beklenen bantlar: " + "; ".join(f"{_bp(a)} / {_bp(b)} bp" for a, b in close)
    return None


def high_calibration_error(ctx: Context, p: Mapping[str, Any]) -> str | None:
    cal = ctx.calibration
    if cal is None:
        return None
    loo, r2 = float(p.get("en_fazla_loo_yuzde", 5.0)), float(p.get("en_az_r2", 0.98))
    # R² is undefined for local interpolation (exact at the ladder bands): only the LOO error is checked then
    if cal.loo_mean_pct > loo or (cal.r2 is not None and cal.r2 < r2):
        return (f"Kalibrasyon ({cal.label}): {cal.r2_text}, ortalama LOO hatası {cal.loo_mean_pct:.2f} % "
                f"(eşik: R² ≥ {r2}, LOO ≤ {loo} %)")
    return None


CONDITIONS: dict[str, ConditionFn] = {
    "eksik_bant_var": missing_bands,
    "fazla_bant_var": extra_bands,
    "fazla_bant_arada": extra_between,
    "fazla_bant_arada_veya_komsu_toplam": extra_between_or_adjacent_sum,
    "fazla_bant_altta_beklenenler_var": extra_below_with_expected_seen,
    "fazla_bant_ustte": extra_above,
    "metilasyon_ortusmesi": methylation_block,
    "cpg_duyarli_eksik": cpg_sensitive_missing,
    "kesilmemis_tek_bant": uncut,
    "halkasal_fazla_bant": circular_extra,
    "sistematik_sapma": systematic_deviation,
    "sistematik_kayma": systematic_shift,
    "birlesmis_beklenen_bant": merged_expected_band,
    "eksik_bant_yakin_parca": missing_near_fragment,
    "birlikte_goc_adayi": comigration_candidate,
    "kalibrasyon_hatasi_yuksek": high_calibration_error,
}


@dataclass(frozen=True)
class ExpertRule:
    id: str
    name: str
    function: str
    params: dict[str, Any]
    explanation: str
    limitation: str
    source: str
    kind: str = ""  # e.g. "model kuralı (DigestTwin yöntemi)"
    show: tuple[tuple[str, str], ...] = ()  # (DNA source class, tam | not | gizli)
    note_text: str = ""
    precedes: tuple[str, ...] = ()  # rule ids shown later ("daha düşük olasılık") for the same missing band
    display: str = ""  # "bilgi": information note, not an explanation of a mismatch

    def show_for(self, dna_source: str) -> str:
        return dict(self.show).get(dna_source_class(dna_source), SHOW_FULL)


@dataclass(frozen=True)
class RuleBase:
    active: tuple[ExpertRule, ...]
    inactive: tuple[tuple[str, str], ...]  # (rule id, reason)
    source: str = ""


@dataclass(frozen=True)
class Finding:
    rule: ExpertRule
    evidence: str
    level: str = LEVEL_FULL  # LEVEL_FULL / LEVEL_LOWER / LEVEL_NOTE / LEVEL_INFO
    note: str = ""  # why the level is lower, or the one-line note text


@dataclass(frozen=True)
class ExpertResult:
    findings: tuple[Finding, ...]  # full explanations, then lower-probability ones, then notes, then information
    message: str | None  # WAITING / NONE_FIRED / None
    inactive: tuple[tuple[str, str], ...] = field(default_factory=tuple)
    dna_source: str = DNA_SOURCE_UNKNOWN

    @property
    def explanations(self) -> tuple[Finding, ...]:
        return tuple(f for f in self.findings if f.level in (LEVEL_FULL, LEVEL_LOWER))

    @property
    def info(self) -> tuple[Finding, ...]:
        return tuple(f for f in self.findings if f.level == LEVEL_INFO)

    @property
    def notes(self) -> tuple[Finding, ...]:
        return tuple(f for f in self.findings if f.level == LEVEL_NOTE)


def _todo(value: object) -> bool:
    return not value or not str(value).strip() or str(value).strip().upper().startswith("TODO")


def load_rules(path: str | Path = DEFAULT_RULES) -> RuleBase:
    try:
        data = yaml.safe_load(Path(path).read_text(encoding="utf-8")) or {}
    except (OSError, yaml.YAMLError) as exc:
        raise ConfigError(f"Kural dosyası okunamadı: {exc}") from exc
    active, inactive = [], []
    for i, raw in enumerate(data.get("rules") or [], start=1):
        raw = raw or {}
        rid = str(raw.get("id") or f"kural {i}")
        cond = raw.get("kosul") or {}
        fn = str(cond.get("fonksiyon") or "")
        show = {str(k): str(v) for k, v in (raw.get("dna_kaynagi") or {}).items()}
        if fn not in CONDITIONS:
            inactive.append((rid, f"bilinmeyen koşul fonksiyonu: {fn!r}"))
        elif _todo(raw.get("kaynak")):
            inactive.append((rid, f"{raw.get('ad') or rid}: kaynak yok veya TODO, pasif"))
        elif _todo(raw.get("aciklama")):
            inactive.append((rid, f"{raw.get('ad') or rid}: açıklama yok veya TODO, pasif"))
        elif any(v not in (SHOW_FULL, SHOW_NOTE, SHOW_HIDDEN) for v in show.values()):
            inactive.append((rid, "dna_kaynagi değeri tam / not / gizli olmalı"))
        elif SHOW_NOTE in show.values() and _todo(raw.get("not_metni")):
            inactive.append((rid, "dna_kaynagi 'not' diyor ama not_metni yok"))
        else:
            active.append(ExpertRule(rid, str(raw.get("ad") or rid), fn, dict(cond.get("parametreler") or {}),
                                     str(raw["aciklama"]), str(raw.get("sinirlilik") or ""), str(raw["kaynak"]),
                                     str(raw.get("tur") or ""), tuple(show.items()), str(raw.get("not_metni") or ""),
                                     tuple(str(x) for x in (raw.get("oncelikli_oldugu") or ())),
                                     str(raw.get("gosterim") or "")))
    return RuleBase(tuple(active), tuple(inactive), str(data.get("source") or ""))


def run_rules(rules: RuleBase, ctx: Context) -> ExpertResult:
    if not rules.active:
        return ExpertResult((), WAITING, rules.inactive, ctx.dna_source)
    fired: list[tuple[ExpertRule, str, Evidence]] = []
    for rule in rules.active:
        show = rule.show_for(ctx.dna_source)
        if show == SHOW_HIDDEN:
            continue
        ev = CONDITIONS[rule.function](ctx, rule.params)
        if ev:
            fired.append((rule, show, ev if isinstance(ev, Evidence) else Evidence(((None, ev),))))
    # bands claimed by a higher-priority rule (e.g. K8 co-migration) for the rules it precedes (e.g. K4, K4b)
    claimed: dict[str, dict[float, str]] = {}
    for rule, _, ev in fired:
        for target in rule.precedes:
            for band, _text in ev.parts:
                if band is not None:
                    claimed.setdefault(target, {})[band] = rule.id
    extra_bps = {o.bp for o in ctx.match.extra}
    full, lower, notes, info = [], [], [], []
    for rule, show, ev in fired:
        if rule.display == DISPLAY_INFO:
            info.append(Finding(rule, ev.text, LEVEL_INFO))
            continue
        if show == SHOW_NOTE:
            notes.append(Finding(rule, ev.text, LEVEL_NOTE, rule.note_text))
            continue
        taken = claimed.get(rule.id, {})
        keep = tuple(b for b, _ in ev.parts if b not in taken)
        moved = tuple(b for b, _ in ev.parts if b in taken)
        if keep:
            full.append(Finding(rule, ev.text_for(keep)))
        if moved:
            by = ", ".join(sorted({taken[b] for b in moved}))
            kind = "fazla" if all(b in extra_bps for b in moved) else "eksik"
            lower.append(Finding(rule, ev.text_for(moved), LEVEL_LOWER,
                                 f"aynı {kind} bant için {by} daha olası; bu açıklama daha düşük olasılıkla"))
    findings = tuple(full + lower + notes + info)
    return ExpertResult(findings, None if (full or lower) else NONE_FIRED, rules.inactive, ctx.dna_source)
