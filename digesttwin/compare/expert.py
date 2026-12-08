"""Rule-based expert system: "possible explanations" for expected–observed differences.

Rules live in config/expert_rules.yaml. A condition names one of the fixed
condition functions in CONDITIONS plus parameters; there is no eval/exec and
an unknown function name only disables the rule. A rule is active only when
its source and explanation are filled and not TODO. Explanation texts come
from the rule file (written from sources by Merve); this module never writes
biological explanations itself, it only reports the observation (evidence)
that made a condition true.
"""

from __future__ import annotations

import math
from collections.abc import Callable, Mapping
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import yaml

from digesttwin.compare.matching import ExpectedBand, MatchResult, ObservedBand
from digesttwin.enzymes import resolve_enzyme
from digesttwin.exceptions import ConfigError, DigestTwinError
from digesttwin.image.calibration import Calibration
from digesttwin.methylation import CPG, DAM, DCM, MOTIF_TEXT, is_sensitive, overlapping_motifs, site_start
from digesttwin.models import CutSite, DigestResult

DEFAULT_RULES = Path(__file__).resolve().parents[2] / "config" / "expert_rules.yaml"
WAITING = "Kural tabanı bekleniyor (Merve)"
NONE_FIRED = "Hiçbir kural tetiklenmedi."


@dataclass(frozen=True)
class Context:
    match: MatchResult
    calibration: Calibration | None
    sequence: str | None = None  # DNA of the expected source (needed by the methylation rule)
    circular: bool = False
    digest: DigestResult | None = None  # digest behind the expected fragments (cut sites of each fragment)
    methylation: Mapping[str, Mapping[str, str]] = field(default_factory=dict)  # enzyme -> {dam, dcm, cpg}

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


ConditionFn = Callable[[Context, Mapping[str, Any]], str | None]  # evidence text when the condition holds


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


def extra_between(ctx: Context, p: Mapping[str, Any]) -> str | None:
    r = _extra_where(ctx, "arasinda")
    if r:
        hits, lo, hi = r
        return (f"Beklenmeyen bant(lar) {', '.join(_bp(o.bp) for o in hits)} bp, beklenen en küçük ({_bp(lo)} bp) ile "
                f"en büyük ({_bp(hi)} bp) bant arasında")
    return None


def extra_below_with_expected_seen(ctx: Context, p: Mapping[str, Any]) -> str | None:
    r = _extra_where(ctx, "altinda")
    ratio = ctx.match.match_ratio
    need = float(p.get("en_az_eslesme_orani", 0.8))
    if r and ratio is not None and ratio >= need:
        hits, lo, _ = r
        return (f"Beklenmeyen bant(lar) {', '.join(_bp(o.bp) for o in hits)} bp, beklenen en küçük banttan ({_bp(lo)} bp) "
                f"küçük; beklenen bantların {ratio:.0%}'i gözlendi (eşik {need:.0%})")
    return None


def extra_above(ctx: Context, p: Mapping[str, Any]) -> str | None:
    r = _extra_where(ctx, "ustunde")
    if r:
        hits, _, hi = r
        return f"Beklenmeyen bant(lar) {', '.join(_bp(o.bp) for o in hits)} bp, beklenen en büyük banttan ({_bp(hi)} bp) büyük"
    return None


def methylation_block(ctx: Context, p: Mapping[str, Any]) -> str | None:
    """Missing band whose cut is made by a Dam/Dcm-sensitive enzyme whose site overlaps GATC / CC(A/T)GG in the sequence."""
    if not ctx.sequence or ctx.digest is None or not ctx.match.missing:
        return None
    kinds = [k for k in (p.get("turler") or (DAM, DCM)) if k in (DAM, DCM)]
    notes = []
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
                        notes.append(f"eksik {_bp(band.bp)} bp: {enzyme} kesimi (konum {cut.position}, tanıma bölgesi "
                                     f"{start}–{start + size - 1}) {MOTIF_TEXT[kind]} ile örtüşüyor (motif başı "
                                     f"{', '.join(map(str, motifs))}); {enzyme} {kind}: {ctx.methylation[enzyme][kind]}")
    return "; ".join(dict.fromkeys(notes)) or None


def cpg_sensitive_missing(ctx: Context, p: Mapping[str, Any]) -> str | None:
    if ctx.digest is None or not ctx.match.missing:
        return None
    notes = []
    for band in ctx.match.missing:
        for cut in ctx.cuts_of_band(band):
            for enzyme in cut.enzymes:
                if is_sensitive(ctx.methylation.get(enzyme), CPG):
                    notes.append(f"eksik {_bp(band.bp)} bp: {enzyme} kesimi (konum {cut.position}); {enzyme} CpG: "
                                 f"{ctx.methylation[enzyme][CPG]}")
    return "; ".join(dict.fromkeys(notes)) or None


def uncut(ctx: Context, p: Mapping[str, Any]) -> str | None:
    """Exactly one observed band, at the uncut DNA length (within tolerance), although cuts were expected."""
    if ctx.digest is None or not ctx.digest.cut_sites:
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


def systematic_shift(ctx: Context, p: Mapping[str, Any]) -> str | None:
    errors = [pair.error_pct for pair in ctx.match.pairs]
    if len(errors) < int(p.get("en_az_cift", 3)):
        return None
    larger = str(p.get("yon", "buyuk")) == "buyuk"
    sign_ok = [e > 0 for e in errors] if larger else [e < 0 for e in errors]
    mean = sum(errors) / len(errors)
    if sum(sign_ok) / len(errors) >= float(p.get("oran", 0.8)) and (mean if larger else -mean) >= float(p.get("en_az_yuzde", 3.0)):
        return f"{len(errors)} eşleşmenin {sum(sign_ok)} tanesinde gözlenen {'büyük' if larger else 'küçük'}; ortalama hata {mean:+.1f} %"
    return None


def comigration_candidate(ctx: Context, p: Mapping[str, Any]) -> str | None:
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
    "fazla_bant_altta_beklenenler_var": extra_below_with_expected_seen,
    "fazla_bant_ustte": extra_above,
    "metilasyon_ortusmesi": methylation_block,
    "cpg_duyarli_eksik": cpg_sensitive_missing,
    "kesilmemis_tek_bant": uncut,
    "halkasal_fazla_bant": circular_extra,
    "sistematik_kayma": systematic_shift,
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


@dataclass(frozen=True)
class RuleBase:
    active: tuple[ExpertRule, ...]
    inactive: tuple[tuple[str, str], ...]  # (rule id, reason)
    source: str = ""


@dataclass(frozen=True)
class Finding:
    rule: ExpertRule
    evidence: str


@dataclass(frozen=True)
class ExpertResult:
    findings: tuple[Finding, ...]
    message: str | None  # WAITING / NONE_FIRED / None
    inactive: tuple[tuple[str, str], ...] = field(default_factory=tuple)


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
        if fn not in CONDITIONS:
            inactive.append((rid, f"bilinmeyen koşul fonksiyonu: {fn!r}"))
        elif _todo(raw.get("kaynak")):
            inactive.append((rid, f"{raw.get('ad') or rid}: kaynak yok veya TODO, pasif"))
        elif _todo(raw.get("aciklama")):
            inactive.append((rid, f"{raw.get('ad') or rid}: açıklama yok veya TODO, pasif"))
        else:
            active.append(ExpertRule(rid, str(raw.get("ad") or rid), fn, dict(cond.get("parametreler") or {}),
                                     str(raw["aciklama"]), str(raw.get("sinirlilik") or ""), str(raw["kaynak"]),
                                     str(raw.get("tur") or "")))
    return RuleBase(tuple(active), tuple(inactive), str(data.get("source") or ""))


def run_rules(rules: RuleBase, ctx: Context) -> ExpertResult:
    if not rules.active:
        return ExpertResult((), WAITING, rules.inactive)
    findings = []
    for rule in rules.active:
        evidence = CONDITIONS[rule.function](ctx, rule.params)
        if evidence:
            findings.append(Finding(rule, evidence))
    return ExpertResult(tuple(findings), None if findings else NONE_FIRED, rules.inactive)
