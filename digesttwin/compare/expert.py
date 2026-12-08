"""Rule-based expert system: "possible explanations" for expected–observed differences.

Rules live in config/expert_rules.yaml. A condition names one of the fixed
condition functions in CONDITIONS plus parameters; there is no eval/exec and
an unknown function name only disables the rule. A rule is active only when
its source and explanation are filled and not TODO. Explanation texts come
from the rule file (written from sources by Merve); this module never writes
biological explanations itself.
"""

from __future__ import annotations

import math
from collections.abc import Callable, Mapping
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import yaml

from digesttwin.compare.matching import MatchResult
from digesttwin.exceptions import ConfigError
from digesttwin.image.calibration import Calibration

DEFAULT_RULES = Path(__file__).resolve().parents[2] / "config" / "expert_rules.yaml"
WAITING = "Kural tabanı bekleniyor (Merve)"
NONE_FIRED = "Hiçbir kural tetiklenmedi."


@dataclass(frozen=True)
class Context:
    match: MatchResult
    calibration: Calibration | None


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
            inactive.append((rid, "kaynak yok veya TODO"))
        elif _todo(raw.get("aciklama")):
            inactive.append((rid, "açıklama yok veya TODO"))
        else:
            active.append(ExpertRule(rid, str(raw.get("ad") or rid), fn, dict(cond.get("parametreler") or {}),
                                     str(raw["aciklama"]), str(raw.get("sinirlilik") or ""), str(raw["kaynak"])))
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
