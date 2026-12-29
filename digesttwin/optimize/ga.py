"""Genetic algorithm (DEAP) for enzyme combinations.

Reproducibility
---------------
DEAP's operators (selTournament, cxOnePoint, mutFlipBit) draw from Python's
global ``random`` module. run_ga() therefore, inside a module-level lock:

1. saves the global random state,
2. seeds it with ``seed`` and runs the whole GA (initialisation, operators,
   repair all use the same seeded global stream),
3. restores the previous global state.

So the same seed gives the same run, other code that uses ``random`` is not
disturbed, and two simultaneous runs (e.g. two Streamlit sessions) cannot
interleave their random numbers.

DEAP classes are created once under unique names (DTFitnessMax,
DTIndividual); repeated imports / Streamlit reruns do not re-create them.
"""

from __future__ import annotations

import random
import threading
import time
from dataclasses import dataclass, field
from pathlib import Path

import yaml
from deap import base, creator, tools

from digesttwin.exceptions import ConfigError
from digesttwin.optimize.fitness import DEFAULT_CONFIG, Evaluator, FitnessResult, require_a_cut, sort_key

_LOCK = threading.Lock()


@dataclass(frozen=True)
class GAConfig:
    population: int = 30
    generations: int = 20
    cxpb: float = 0.7
    mutpb: float = 0.2
    indpb: float | None = None  # None -> 1 / catalogue size
    tournament_size: int = 3
    elite: int = 2

    def __post_init__(self) -> None:
        if self.population < 2 or self.generations < 0:
            raise ConfigError("GA: popülasyon en az 2, nesil sayısı negatif olmamalı.")
        if not (0 <= self.cxpb <= 1 and 0 <= self.mutpb <= 1):
            raise ConfigError("GA: olasılıklar 0 ile 1 arasında olmalı.")
        if self.indpb is not None and not 0 < self.indpb <= 1:
            raise ConfigError("GA: indpb 0 ile 1 arasında olmalı.")
        if self.tournament_size < 1 or not 0 <= self.elite < self.population:
            raise ConfigError("GA: turnuva boyutu en az 1, elit sayısı popülasyondan küçük olmalı.")


def load_ga_config(path: str | Path = DEFAULT_CONFIG) -> GAConfig:
    try:
        data = (yaml.safe_load(Path(path).read_text(encoding="utf-8")) or {})["ga"]
        return GAConfig(
            population=int(data["population"]),
            generations=int(data["generations"]),
            cxpb=float(data["cxpb"]),
            mutpb=float(data["mutpb"]),
            indpb=None if data.get("indpb") is None else float(data["indpb"]),
            tournament_size=int(data["tournament_size"]),
            elite=int(data["elite"]),
        )
    except (OSError, yaml.YAMLError, KeyError, TypeError, ValueError) as exc:
        raise ConfigError(f"fitness.yaml 'ga' bölümü okunamadı: {exc}") from exc


def ensure_deap_classes() -> None:
    """Create DEAP classes once (safe on Streamlit reruns)."""
    if not hasattr(creator, "DTFitnessMax"):
        creator.create("DTFitnessMax", base.Fitness, weights=(1.0,))
    if not hasattr(creator, "DTIndividual"):
        creator.create("DTIndividual", list, fitness=creator.DTFitnessMax)


@dataclass
class GAResult:
    best: FitnessResult
    history: list[dict[str, float]]  # per generation: gen, best, mean
    unique_evaluations: int
    total_calls: int
    seconds: float
    seed: int
    k: int
    top: list[FitnessResult] = field(default_factory=list)


def repair(bits: list[int], k: int, rng: random.Random | None = None) -> bool:
    """Force 1 <= enzymes <= k in place; return True if changed. Seed-dependent via ``rng``."""
    rng = rng or random  # type: ignore[assignment]
    n = len(bits)
    k = max(1, min(k, n))
    ones = [j for j, b in enumerate(bits) if b]
    changed = False
    if len(ones) > k:
        for j in rng.sample(ones, len(ones) - k):
            bits[j] = 0
        changed = True
    elif not ones:
        bits[rng.randrange(n)] = 1
        changed = True
    return changed


def _random_individual(n: int, k: int) -> list[int]:
    bits = [0] * n
    for j in random.sample(range(n), random.randint(1, k)):
        bits[j] = 1
    return creator.DTIndividual(bits)


def run_ga(evaluator: Evaluator, k: int, seed: int, cfg: GAConfig | None = None) -> GAResult:
    """Run the GA; see module docstring for reproducibility."""
    cfg = cfg or GAConfig()
    ensure_deap_classes()
    n = evaluator.n
    if n == 0:
        raise ConfigError("Katalog boş; optimizasyon yapılamaz.")
    require_a_cut(evaluator.index)  # no cut at all: no valid combination (NoCuttingEnzymeError)
    k = max(1, min(k, n))
    indpb = cfg.indpb if cfg.indpb is not None else 1.0 / n
    elite = min(cfg.elite, cfg.population - 1)

    toolbox = base.Toolbox()
    toolbox.register("select", tools.selTournament, tournsize=cfg.tournament_size)
    toolbox.register("mate", tools.cxOnePoint)
    toolbox.register("mutate", tools.mutFlipBit, indpb=indpb)

    def assign(ind: list[int]) -> None:
        ind.fitness.values = (evaluator.evaluate_bits(ind).total,)

    def rank(ind: list[int]) -> tuple:
        return sort_key(evaluator.evaluate_bits(ind))

    calls0, unique0 = evaluator.total_calls, evaluator.unique_evaluations
    start = time.perf_counter()
    with _LOCK:
        saved = random.getstate()
        try:
            random.seed(seed)
            pop = [_random_individual(n, k) for _ in range(cfg.population)]
            for ind in pop:
                assign(ind)
            history: list[dict[str, float]] = []

            def record(gen: int) -> None:
                values = [ind.fitness.values[0] for ind in pop]
                history.append({"gen": gen, "best": max(values), "mean": sum(values) / len(values)})

            record(0)
            for gen in range(1, cfg.generations + 1):
                elites = [toolbox.clone(ind) for ind in sorted(pop, key=rank)[:elite]]
                offspring = [toolbox.clone(ind) for ind in toolbox.select(pop, cfg.population - elite)]
                if n >= 2:  # cxOnePoint needs at least 2 genes
                    for a, b in zip(offspring[::2], offspring[1::2]):
                        if random.random() < cfg.cxpb:
                            toolbox.mate(a, b)
                            del a.fitness.values, b.fitness.values
                for ind in offspring:
                    if random.random() < cfg.mutpb:
                        toolbox.mutate(ind)
                        del ind.fitness.values
                    if repair(ind, k) and ind.fitness.valid:
                        del ind.fitness.values
                for ind in offspring:
                    if not ind.fitness.valid:
                        assign(ind)
                pop[:] = elites + offspring
                record(gen)
        finally:
            random.setstate(saved)
    seconds = time.perf_counter() - start

    # Best combination seen during the run (elitism keeps it in the population).
    # Use a fresh Evaluator per run so that the cache holds only this run's combinations.
    evaluated = evaluator.best(top=5)
    return GAResult(
        best=evaluated[0],
        history=history,
        unique_evaluations=evaluator.unique_evaluations - unique0,
        total_calls=evaluator.total_calls - calls0,
        seconds=seconds,
        seed=seed,
        k=k,
        top=evaluated[:5],
    )
