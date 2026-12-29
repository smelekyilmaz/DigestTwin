"""Baselines: exhaustive search (true optimum) and budgeted random search."""

from __future__ import annotations

import heapq
import itertools
import math
import random
import time
from collections.abc import Iterator
from dataclasses import dataclass, field

from digesttwin.exceptions import SearchLimitError
from digesttwin.optimize.fitness import Evaluator, FitnessResult, require_a_cut, sort_key

UI_EXHAUSTIVE_LIMIT = 200_000


def space_size(n: int, k: int) -> int:
    """Number of non-empty combinations with at most k of n enzymes."""
    return sum(math.comb(n, m) for m in range(1, min(k, n) + 1))


def iter_combinations(n: int, k: int) -> Iterator[tuple[int, ...]]:
    """All combinations of 1..k catalogue indices, in a fixed order."""
    for m in range(1, min(k, n) + 1):
        yield from itertools.combinations(range(n), m)


@dataclass
class SearchResult:
    method: str
    best: FitnessResult
    unique_evaluations: int
    total_calls: int
    seconds: float
    seed: int | None = None
    top: list[FitnessResult] = field(default_factory=list)


def exhaustive_search(evaluator: Evaluator, k: int, limit: int | None = UI_EXHAUSTIVE_LIMIT, top: int = 5) -> SearchResult:
    """Evaluate every combination of 1..k enzymes: the true optimum.

    ``limit`` = maximum allowed space size (None = no limit, e.g. for the
    one-off 40/<=5 experiment). Results are not cached (each combination is
    visited once), only the best ``top`` are kept, so memory stays small.
    """
    require_a_cut(evaluator.index)  # no cut at all: no valid combination (NoCuttingEnzymeError)
    size = space_size(evaluator.n, k)
    if limit is not None and size > limit:
        raise SearchLimitError(
            f"Kombinasyon uzayı {size:,} > sınır {limit:,}; tam arama uygulanmadı.".replace(",", ".")
        )
    calls0, unique0 = evaluator.total_calls, evaluator.unique_evaluations
    start = time.perf_counter()
    # nsmallest streams the generator and keeps only `top` results in memory.
    # Every combination is evaluated (counted); redundant ones are not ranked
    # (they never beat their reduced version, which is also in the space).
    results = heapq.nsmallest(
        top,
        (r for r in (evaluator.evaluate_combo(c, store=False) for c in iter_combinations(evaluator.n, k))
         if not r.is_redundant),
        key=sort_key,
    )
    seconds = time.perf_counter() - start
    return SearchResult("Tam arama", results[0], evaluator.unique_evaluations - unique0,
                        evaluator.total_calls - calls0, seconds, None, results)


def random_search(evaluator: Evaluator, k: int, budget: int, seed: int) -> SearchResult:
    """Sample ``budget`` distinct combinations uniformly from the 1..k space.

    Uses its own random.Random(seed); the global random state is untouched.
    This is a budgeted search, not an exhaustive one.
    """
    require_a_cut(evaluator.index)  # no cut at all: no valid combination (NoCuttingEnzymeError)
    n = evaluator.n
    k = max(1, min(k, n))
    budget = max(1, min(budget, space_size(n, k)))
    rng = random.Random(seed)
    sizes = list(range(1, k + 1))
    weights = [math.comb(n, m) for m in sizes]  # uniform over all combinations
    seen: set[tuple[int, ...]] = set()
    calls0, unique0 = evaluator.total_calls, evaluator.unique_evaluations
    start = time.perf_counter()
    while len(seen) < budget:
        m = rng.choices(sizes, weights)[0]
        combo = tuple(sorted(rng.sample(range(n), m)))
        if combo in seen:
            continue
        seen.add(combo)
        evaluator.evaluate_combo(combo)
    seconds = time.perf_counter() - start
    results = evaluator.best(top=5)
    return SearchResult("Rastgele arama", results[0], evaluator.unique_evaluations - unique0,
                        evaluator.total_calls - calls0, seconds, seed, results)
