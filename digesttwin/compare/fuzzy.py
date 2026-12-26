"""Fuzzy agreement score (Mamdani, no extra library).

Inputs: match ratio, mean absolute % bp error, number of extra bands.
Membership functions (triangle/trapezoid), rules and categories come from
config/fuzzy.yaml (model choices, not validated thresholds). Inference:
AND = min, aggregation = max, defuzzification = centroid on a 0–100 grid.

Rescaling: a centroid can never reach the ends of the output universe (the
centroid of the highest set alone is below 100). The reported score is the
raw centroid rescaled linearly between the lowest and highest possible
centroid, which are the centroids of the lowest and the highest output set at
full membership (clipping a set lowers its extreme, combining sets moves the
centroid inwards):

    score = 100 · (raw − c_min) / (c_max − c_min), clipped to [0, 100]

so a perfect match gives 100 and the worst case 0. The raw centroid is kept.

The score is a model output, not a probability that the experiment is
correct. Without enough data (no calibration, no comparable expected bands,
no calibrated observed bands) no score is produced.
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np
import yaml

from digesttwin.exceptions import ConfigError

DEFAULT_FUZZY = Path(__file__).resolve().parents[2] / "config" / "fuzzy.yaml"
INPUT_NAMES = ("match_ratio", "error_pct", "extra_bands")
INPUT_LABELS = {"match_ratio": "Eşleşme oranı", "error_pct": "Ortalama % bp hatası", "extra_bands": "Fazla bant sayısı"}
SCORE_NOTE = "Uyum puanı model çıktısıdır; deneyin doğruluk olasılığı değildir."
# Turkish display names of the fuzzy set codes in config/fuzzy.yaml (display only; the codes stay in the YAML).
SET_LABELS = {"cok_iyi": "çok iyi", "iyi": "iyi", "orta": "orta", "zayif": "zayıf", "dusuk": "düşük",
              "yuksek": "yüksek", "yok": "yok", "az": "az", "cok": "çok"}


def set_label(name: str) -> str:
    """Turkish display name of a fuzzy set code (unknown codes: underscores become spaces)."""
    return SET_LABELS.get(name, name.replace("_", " "))


def _edge(x: np.ndarray, lo: float, hi: float, rising: bool) -> np.ndarray:
    """Linear edge from lo to hi; a vertical edge when lo == hi."""
    if hi > lo:
        return (x - lo) / (hi - lo) if rising else (hi - x) / (hi - lo)
    return (x >= lo).astype(float) if rising else (x <= hi).astype(float)


def trimf(x: np.ndarray | float, a: float, b: float, c: float) -> np.ndarray:
    """Triangle: 0 at a, 1 at b, 0 at c."""
    x = np.asarray(x, dtype=float)
    return np.clip(np.minimum(_edge(x, a, b, True), _edge(x, b, c, False)), 0.0, 1.0)


def trapmf(x: np.ndarray | float, a: float, b: float, c: float, d: float) -> np.ndarray:
    """Trapezoid: 0 at a, 1 between b and c, 0 at d."""
    x = np.asarray(x, dtype=float)
    return np.clip(np.minimum(_edge(x, a, b, True), _edge(x, c, d, False)), 0.0, 1.0)


@dataclass(frozen=True)
class FuzzySet:
    name: str
    kind: str  # tri | trap
    params: tuple[float, ...]

    def mu(self, x: np.ndarray | float) -> np.ndarray:
        return trimf(x, *self.params) if self.kind == "tri" else trapmf(x, *self.params)


@dataclass(frozen=True)
class Variable:
    name: str
    universe: tuple[float, float]
    sets: tuple[FuzzySet, ...]

    def get(self, name: str) -> FuzzySet:
        for s in self.sets:
            if s.name == name:
                return s
        raise ConfigError(f"fuzzy.yaml: '{self.name}' değişkeninde '{name}' kümesi yok.")

    def clamp(self, x: float) -> float:
        return float(min(max(x, self.universe[0]), self.universe[1]))


@dataclass(frozen=True)
class Rule:
    id: str
    conditions: tuple[tuple[str, str], ...]  # (input name, set name)
    output: str


def _grid(var: "Variable") -> np.ndarray:
    return np.linspace(var.universe[0], var.universe[1], 1001)


SCALE_FORMULA = "puan = 100 · (ham − c_min) / (c_max − c_min), [0, 100] aralığına kırpılır"


@dataclass(frozen=True)
class FuzzyConfig:
    inputs: dict[str, Variable]
    output: Variable
    rules: tuple[Rule, ...]
    categories: tuple[tuple[float, str], ...]  # (min score, name), highest first
    tolerance_pct: float
    simple: dict[str, Any]
    source: str
    min_coverage: float = 0.5

    @property
    def centroid_bounds(self) -> tuple[float, float]:
        """(lowest, highest) possible centroid: centroids of the extreme output sets at full membership."""
        grid = _grid(self.output)
        centroids = [float((grid * s.mu(grid)).sum() / s.mu(grid).sum()) for s in self.output.sets]
        return min(centroids), max(centroids)

    def rescale(self, raw: float) -> float:
        lo, hi = self.centroid_bounds
        return float(min(100.0, max(0.0, 100.0 * (raw - lo) / (hi - lo))))


def _sets(raw: Mapping[str, Any]) -> tuple[FuzzySet, ...]:
    out = []
    for name, spec in raw.items():
        kind = "tri" if "tri" in spec else "trap"
        params = tuple(float(v) for v in spec[kind])
        if len(params) != (3 if kind == "tri" else 4) or list(params) != sorted(params):
            raise ConfigError(f"fuzzy.yaml: '{name}' kümesinin parametreleri geçersiz: {params}")
        out.append(FuzzySet(name, kind, params))
    return tuple(out)


def load_fuzzy_config(path: str | Path = DEFAULT_FUZZY) -> FuzzyConfig:
    try:
        data = yaml.safe_load(Path(path).read_text(encoding="utf-8")) or {}
        inputs = {n: Variable(n, tuple(data["inputs"][n]["universe"]), _sets(data["inputs"][n]["sets"])) for n in INPUT_NAMES}
        out_raw = data["output"]["score"]
        output = Variable("score", tuple(out_raw["universe"]), _sets(out_raw["sets"]))
        rules = []
        for r in data["rules"]:
            conds = tuple((str(k), str(v)) for k, v in r["if"].items())
            for k, v in conds:
                if k not in inputs:
                    raise ConfigError(f"fuzzy.yaml: kural {r['id']} bilinmeyen girdi '{k}'.")
                inputs[k].get(v)
            output.get(str(r["then"]))
            rules.append(Rule(str(r["id"]), conds, str(r["then"])))
        cats = tuple(sorted(((float(c["min"]), str(c["name"])) for c in data["categories"]), reverse=True))
        return FuzzyConfig(inputs, output, tuple(rules), cats, float(data["matching"]["tolerance_pct"]),
                           dict(data.get("simple_threshold") or {}), str(data.get("source", "")),
                           float((data.get("coverage") or {}).get("min_ratio", 0.5)))
    except (OSError, yaml.YAMLError, KeyError, TypeError, ValueError) as exc:
        raise ConfigError(f"fuzzy.yaml okunamadı: {exc}") from exc


@dataclass(frozen=True)
class FuzzyInputs:
    match_ratio: float
    error_pct: float
    extra_bands: float
    notes: tuple[str, ...] = ()

    def as_dict(self) -> dict[str, float]:
        return {"match_ratio": self.match_ratio, "error_pct": self.error_pct, "extra_bands": self.extra_bands}


@dataclass(frozen=True)
class FuzzyResult:
    score: float | None  # rescaled 0–100 (see module docstring)
    category: str | None
    reason: str | None  # why no score
    inputs: FuzzyInputs | None = None
    raw_score: float | None = None  # centroid before rescaling
    memberships: dict[str, dict[str, float]] = field(default_factory=dict)
    fired: tuple[tuple[str, float, str], ...] = ()  # (rule id, degree, output set)


def inputs_from(match_ratio: float | None, mean_error_pct: float | None, extra: int, cfg: FuzzyConfig) -> FuzzyInputs:
    notes = []
    error = mean_error_pct
    if error is None:  # no matched pair: error undefined -> treated as the worst value of the universe
        error = cfg.inputs["error_pct"].universe[1]
        notes.append("Eşleşen çift yok: ortalama hata tanımsız, en kötü değer (evrenin üst sınırı) kullanıldı.")
    return FuzzyInputs(float(match_ratio or 0.0), float(error), float(extra), tuple(notes))


def category_for(score: float, cfg: FuzzyConfig) -> str:
    for low, name in cfg.categories:
        if score >= low:
            return name
    return cfg.categories[-1][1]


def fuzzy_score(inputs: FuzzyInputs, cfg: FuzzyConfig) -> FuzzyResult:
    values = {n: cfg.inputs[n].clamp(v) for n, v in inputs.as_dict().items()}
    memberships = {n: {s.name: float(s.mu(values[n])) for s in cfg.inputs[n].sets} for n in INPUT_NAMES}
    grid = _grid(cfg.output)
    aggregate = np.zeros_like(grid)
    fired = []
    for rule in cfg.rules:
        degree = min(memberships[k][v] for k, v in rule.conditions)
        if degree > 0:
            fired.append((rule.id, degree, rule.output))
            aggregate = np.maximum(aggregate, np.minimum(degree, cfg.output.get(rule.output).mu(grid)))
    if aggregate.sum() <= 0:
        return FuzzyResult(score=None, category=None, reason="Hiçbir bulanık kural tetiklenmedi (kural kapsamını kontrol edin).",
                           inputs=inputs, memberships=memberships)
    raw = float((grid * aggregate).sum() / aggregate.sum())
    score = cfg.rescale(raw)
    return FuzzyResult(score=score, category=category_for(score, cfg), reason=None, inputs=inputs,
                       memberships=memberships, fired=tuple(fired), raw_score=raw)


def no_score(reason: str) -> FuzzyResult:
    return FuzzyResult(None, None, reason)


def simple_threshold_score(inputs: FuzzyInputs, cfg: FuzzyConfig) -> float:
    """Ablation baseline: crisp thresholds on the same inputs (config/fuzzy.yaml simple_threshold)."""
    full, partial = cfg.simple["full"], cfg.simple["partial"]
    if (inputs.match_ratio >= full["min_match_ratio"] and inputs.error_pct <= full["max_error_pct"]
            and inputs.extra_bands <= full["max_extra"]):
        return float(full["score"])
    if inputs.match_ratio >= partial["min_match_ratio"] and inputs.error_pct <= partial["max_error_pct"]:
        return float(partial["score"])
    return float(cfg.simple["otherwise_score"])


def membership_curves(var: Variable, points: int = 301) -> tuple[np.ndarray, dict[str, np.ndarray]]:
    x = np.linspace(var.universe[0], var.universe[1], points)
    return x, {s.name: s.mu(x) for s in var.sets}


def describe_rules(cfg: FuzzyConfig) -> list[str]:
    return [f"{r.id}: EĞER " + " VE ".join(f"{INPUT_LABELS[k]} {v}" for k, v in r.conditions) + f" İSE puan {r.output}"
            for r in cfg.rules]

