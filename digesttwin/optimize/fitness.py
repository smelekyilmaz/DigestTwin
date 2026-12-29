"""Fitness of an enzyme combination.

Chromosome: a bit list as long as the catalogue; bit j = 1 means catalogue
enzyme j is used. The catalogue is always passed in (never read from config
here), so tests and experiments can use other catalogues.

Components (each scaled to [0, 1]):

* count      = max(0, 1 - |V - T| / T)
               V = number of fragments with min_bp <= length <= max_bp
               ("visible"), T = target fragment count.
* separation = min(1, d_min / ref_log_diff)
               d_min = smallest |log10(a) - log10(b)| between neighbouring
               visible fragments (sorted by size). Two equal fragments give 0.
               Defined as 0 when V is 0 or 1: there is no pair of bands to
               separate, so it is not rewarded.
* enzyme     = 1 - (m - 1) / (k - 1), clipped to [0, 1]; m = enzymes used,
               k = max_enzymes (1 when k = 1).
* range      = 1 - (N - V) / N; N = all fragments (penalty for fragments
               outside the visible range).

total = (w_count*count + w_separation*separation + w_enzyme*enzyme + w_range*range)
        / (w_count + w_separation + w_enzyme + w_range)

If the combination does not cut (linear: 0 cuts; circular: uncut) or uses no
enzyme, total = 0 (the lowest score) and every component is reported as 0.

Redundant enzymes
-----------------
An enzyme of a combination is *redundant* if it adds no cut: it does not cut
the DNA at all, or every cut it makes is also made by another enzyme of the
same combination (e.g. Acc65I + Asp718I, which cut at the same position).
Removing a redundant enzyme leaves the cut set and therefore the fragments
unchanged; only m decreases, so the enzyme component can only rise. Hence a
combination with a redundant enzyme never scores higher than the same
combination with that enzyme removed (tested). Redundant combinations are
still evaluated (counted) but are never recommended and never listed among
the best alternatives; reduce() gives the canonical non-redundant version
(enzymes removed one at a time in catalogue order, so of two equivalent
enzymes the first one is kept).

The weights and ranges are adjustable model preferences
(config/fitness.yaml), not validated scientific constants.
"""

from __future__ import annotations

import math
from collections.abc import Iterable, Sequence
from dataclasses import asdict, dataclass, field
from pathlib import Path

import yaml

from digesttwin.digest import find_cut_sites, fragments
from digesttwin.exceptions import ConfigError, NoCuttingEnzymeError

DEFAULT_CONFIG = Path(__file__).resolve().parents[2] / "config" / "fitness.yaml"
COMPONENTS = ("count", "separation", "enzyme", "range")

FORMULA_TEXT = (
    "toplam = (w_count·count + w_separation·separation + w_enzyme·enzyme + w_range·range) "
    "/ (w_count + w_separation + w_enzyme + w_range)"
)


@dataclass(frozen=True)
class FitnessConfig:
    min_bp: float = 100.0
    max_bp: float = 10000.0
    target_fragments: int = 4
    ref_log_diff: float = 0.1
    max_enzymes: int = 3
    w_count: float = 0.4
    w_separation: float = 0.3
    w_enzyme: float = 0.1
    w_range: float = 0.2

    def __post_init__(self) -> None:
        if not 0 < self.min_bp < self.max_bp:
            raise ConfigError("Görünür aralık geçersiz: 0 < min_bp < max_bp olmalı.")
        if self.target_fragments < 1:
            raise ConfigError("Hedef parça sayısı en az 1 olmalı.")
        if self.ref_log_diff <= 0:
            raise ConfigError("Referans log farkı pozitif olmalı.")
        if self.max_enzymes < 1:
            raise ConfigError("En fazla enzim sayısı en az 1 olmalı.")
        weights = self.weights
        if any(w < 0 for w in weights.values()) or sum(weights.values()) <= 0:
            raise ConfigError("Ağırlıklar negatif olamaz ve toplamları pozitif olmalı.")

    @property
    def weights(self) -> dict[str, float]:
        return {"count": self.w_count, "separation": self.w_separation, "enzyme": self.w_enzyme, "range": self.w_range}

    def as_dict(self) -> dict[str, float]:
        return asdict(self)


def load_fitness_config(path: str | Path = DEFAULT_CONFIG) -> FitnessConfig:
    try:
        data = yaml.safe_load(Path(path).read_text(encoding="utf-8")) or {}
        rng, w = data["visible_range"], data["weights"]
        return FitnessConfig(
            min_bp=float(rng["min_bp"]),
            max_bp=float(rng["max_bp"]),
            target_fragments=int(data["target_fragments"]),
            ref_log_diff=float(data["ref_log_diff"]),
            max_enzymes=int(data["max_enzymes"]),
            w_count=float(w["count"]),
            w_separation=float(w["separation"]),
            w_enzyme=float(w["enzyme"]),
            w_range=float(w["range"]),
        )
    except (OSError, yaml.YAMLError, KeyError, TypeError, ValueError) as exc:
        raise ConfigError(f"fitness.yaml okunamadı: {exc}") from exc


@dataclass(frozen=True)
class FitnessResult:
    combo: tuple[str, ...]
    total: float
    components: dict[str, float]
    fragments: tuple[int, ...]
    visible: tuple[int, ...]
    d_min: float | None  # smallest neighbour |log10| difference; None if < 2 visible
    no_cut: bool
    notes: tuple[str, ...] = field(default_factory=tuple)
    redundant_enzymes: tuple[str, ...] = ()  # enzymes that each add no cut (see module docstring)

    @property
    def n_enzymes(self) -> int:
        return len(self.combo)

    @property
    def is_redundant(self) -> bool:
        return bool(self.redundant_enzymes)


def sort_key(result: FitnessResult) -> tuple[float, int, tuple[str, ...]]:
    """Ranking used by every method: higher fitness, then fewer enzymes, then names."""
    return (-result.total, len(result.combo), result.combo)


def score_fragments(frags: Sequence[int], n_enzymes: int, cut: bool, cfg: FitnessConfig,
                    combo: tuple[str, ...] = (), redundant: tuple[str, ...] = ()) -> FitnessResult:
    """Compute the fitness of a fragment list (see module docstring)."""
    zero = {c: 0.0 for c in COMPONENTS}
    if n_enzymes == 0:
        return FitnessResult(combo, 0.0, zero, tuple(frags), (), None, True, ("Enzim seçilmedi.",))
    if not cut:
        return FitnessResult(combo, 0.0, zero, tuple(frags), (), None, True, ("Kesim yok: en düşük puan.",),
                             redundant)
    visible = tuple(sorted(f for f in frags if cfg.min_bp <= f <= cfg.max_bp))
    n_all, n_vis = len(frags), len(visible)
    count = max(0.0, 1.0 - abs(n_vis - cfg.target_fragments) / cfg.target_fragments)
    notes: list[str] = []
    if n_vis >= 2:
        logs = [math.log10(f) for f in visible]
        d_min = min(b - a for a, b in zip(logs, logs[1:]))
        separation = min(1.0, d_min / cfg.ref_log_diff)
    else:
        d_min, separation = None, 0.0
        notes.append(f"Görünür parça sayısı {n_vis}: ayrım bileşeni tanımsız, 0 alındı.")
    k = cfg.max_enzymes
    enzyme = 1.0 if k <= 1 else min(1.0, max(0.0, 1.0 - (n_enzymes - 1) / (k - 1)))
    range_score = 1.0 - (n_all - n_vis) / n_all
    components = {"count": count, "separation": separation, "enzyme": enzyme, "range": range_score}
    weights = cfg.weights
    total = sum(weights[c] * components[c] for c in COMPONENTS) / sum(weights.values())
    if redundant:
        notes.append("Gereksiz enzim (yeni kesim katmıyor): " + ", ".join(redundant))
    return FitnessResult(combo, total, components, tuple(frags), visible, d_min, False, tuple(notes), redundant)


class CutIndex:
    """Cut positions of every catalogue enzyme on one DNA, computed once.

    The cuts of a combination are the union of its enzymes' cuts, so a
    combination is evaluated with the same rules as digest() (same cut-site
    deduplication, same fragments()).
    """

    def __init__(self, seq: str, circular: bool, catalog: Sequence[str]) -> None:
        self.length = len(seq)
        self.circular = circular
        self.catalog: tuple[str, ...] = tuple(catalog)
        self.positions: tuple[frozenset[int], ...] = tuple(
            frozenset(s.position for s in find_cut_sites(seq, [name], circular)) for name in self.catalog
        )

    @property
    def non_cutting(self) -> tuple[str, ...]:
        """Catalogue enzymes that do not cut this DNA at all."""
        return tuple(name for name, pos in zip(self.catalog, self.positions) if not pos)

    def redundant(self, key: Sequence[int]) -> tuple[int, ...]:
        """Indices in ``key`` whose cuts are all made by the other enzymes of ``key``."""
        out = []
        for j in key:
            others: set[int] = set()
            for i in key:
                if i != j:
                    others |= self.positions[i]
            if self.positions[j] <= others:
                out.append(j)
        return tuple(out)

    def reduce(self, key: Sequence[int]) -> tuple[int, ...]:
        """Remove redundant enzymes one at a time (catalogue order) until none is left."""
        current = list(sorted(set(key)))
        changed = True
        while changed and len(current) > 1:
            changed = False
            for j in reversed(current):  # drop the last redundant first -> the earliest equivalent enzyme is kept
                rest = [i for i in current if i != j]
                union: set[int] = set()
                for i in rest:
                    union |= self.positions[i]
                if self.positions[j] <= union:
                    current = rest
                    changed = True
                    break
        return tuple(current)


def no_cut_message(n: int) -> str:
    """User message when none of the n catalogue enzymes cuts the DNA."""
    return (f"Katalogdaki {n} enzimin hiçbiri bu DNA'yı kesmiyor; önerilecek kombinasyon yok. Bu sekme daha uzun "
            "DNA'larda (örn. lambda, pBAD24) işe yarar.")


def require_a_cut(index: "CutIndex") -> None:
    """Raise NoCuttingEnzymeError when no catalogue enzyme cuts the DNA (every combination is redundant, so no
    search method has a valid result). Other inputs are not affected."""
    if not any(index.positions):
        raise NoCuttingEnzymeError(no_cut_message(len(index.catalog)))


class Evaluator:
    """Cached fitness evaluation; counts total calls and unique evaluations separately."""

    def __init__(self, index: CutIndex, cfg: FitnessConfig) -> None:
        self.index = index
        self.cfg = cfg
        self.cache: dict[tuple[int, ...], FitnessResult] = {}
        self.total_calls = 0
        self.unique_evaluations = 0

    @property
    def n(self) -> int:
        return len(self.index.catalog)

    def evaluate_combo(self, indices: Iterable[int], store: bool = True) -> FitnessResult:
        key = tuple(sorted(set(indices)))
        self.total_calls += 1
        cached = self.cache.get(key)
        if cached is not None:
            return cached
        self.unique_evaluations += 1
        cuts: set[int] = set()
        for j in key:
            cuts |= self.index.positions[j]
        frags = [f.length for f in fragments(self.index.length, sorted(cuts), self.index.circular)]
        cut = bool(cuts)
        combo = tuple(self.index.catalog[j] for j in key)
        redundant = tuple(self.index.catalog[j] for j in self.index.redundant(key))  # incl. a lone non-cutter
        result = score_fragments(frags, len(key), cut, self.cfg, combo, redundant)
        if store:
            self.cache[key] = result
        return result

    def evaluate_bits(self, bits: Sequence[int]) -> FitnessResult:
        if len(bits) != self.n:
            raise ValueError(f"Kromozom uzunluğu {len(bits)}, katalog boyutu {self.n} olmalı.")
        return self.evaluate_combo(j for j, b in enumerate(bits) if b)

    def best(self, top: int = 1) -> list[FitnessResult]:
        """Best evaluated non-redundant combinations.

        If every evaluated combination is redundant, the reduced version of the
        best one is evaluated (counted) so that a valid recommendation exists.
        """
        ranked = [r for r in sorted(self.cache.values(), key=sort_key) if not r.is_redundant]
        if not ranked and self.cache:
            best_redundant = sorted(self.cache.values(), key=sort_key)[0]
            names = list(self.index.catalog)
            reduced = self.index.reduce([names.index(n) for n in best_redundant.combo])
            ranked = [self.evaluate_combo(reduced)]
        return ranked[:top]


def evaluate(bits: Sequence[int], seq: str, circular: bool, catalog: Sequence[str], cfg: FitnessConfig) -> FitnessResult:
    """One-off evaluation without a shared cache."""
    return Evaluator(CutIndex(seq, circular, catalog), cfg).evaluate_bits(bits)
