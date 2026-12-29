"""Compare GA, budgeted random search and exhaustive search."""

from __future__ import annotations

import statistics
from collections import Counter
from collections.abc import Sequence
from dataclasses import dataclass, field

import pandas as pd

from digesttwin.exceptions import SearchLimitError
from digesttwin.optimize.baselines import UI_EXHAUSTIVE_LIMIT, SearchResult, exhaustive_search, random_search, space_size
from digesttwin.optimize.fitness import CutIndex, Evaluator, FitnessConfig, FitnessResult, require_a_cut, sort_key
from digesttwin.optimize.ga import GAConfig, GAResult, run_ga

COLUMNS = ["Yöntem", "En iyi fitness", "Kombinasyon", "Benzersiz değerlendirme", "Toplam çağrı", "Süre (s)", "Optimuma fark"]


@dataclass
class ComparisonResult:
    table: pd.DataFrame
    ga: GAResult  # run with the base seed (history plot, recommended combination)
    alternatives: pd.DataFrame
    alternatives_source: str
    optimum: FitnessResult | None
    exhaustive_note: str
    space: int
    runs: pd.DataFrame  # one row per method and seed (experiment mode) or per method
    alternative_results: list[FitnessResult] = field(default_factory=list)  # full results behind `alternatives`


def _combo_text(result: FitnessResult) -> str:
    return " + ".join(result.combo) if result.combo else "—"


def _gap(best: float, optimum: FitnessResult | None) -> float | None:
    return None if optimum is None else round(optimum.total - best, 6)


def _alternatives(results: Sequence[FitnessResult]) -> pd.DataFrame:
    rows = [
        {
            "Sıra": i,
            "Kombinasyon": _combo_text(r),
            "Fitness": round(r.total, 4),
            **{f"{c}": round(v, 4) for c, v in r.components.items()},
            "Görünür parçalar (bp)": ", ".join(str(f) for f in r.visible) or "—",
        }
        for i, r in enumerate(sorted(results, key=sort_key)[:5], start=1)
    ]
    return pd.DataFrame(rows)


def compare_methods(
    seq: str,
    circular: bool,
    catalog: Sequence[str],
    cfg: FitnessConfig,
    seed: int,
    ga_cfg: GAConfig | None = None,
    n_seeds: int | None = None,
    exhaustive_limit: int | None = UI_EXHAUSTIVE_LIMIT,
) -> ComparisonResult:
    """Run every method. Each run gets its own Evaluator (separate counters/cache).

    Single mode (n_seeds None): GA(seed), random search with budget = GA's unique
    evaluations (same seed), exhaustive search if the space is within the limit.
    Experiment mode (n_seeds >= 1): GA and random search are repeated with
    seeds seed, seed+1, ...; the table shows mean ± standard deviation.
    """
    index = CutIndex(seq, circular, catalog)  # cut positions computed once, shared
    require_a_cut(index)  # no catalogue enzyme cuts: nothing to compare (NoCuttingEnzymeError)
    k = cfg.max_enzymes
    space = space_size(len(catalog), k)

    optimum_run: SearchResult | None = None
    note = ""
    try:
        optimum_run = exhaustive_search(Evaluator(index, cfg), k, limit=exhaustive_limit)
    except SearchLimitError as exc:
        note = str(exc)
    optimum = optimum_run.best if optimum_run else None

    seeds = [seed] if not n_seeds else [seed + i for i in range(n_seeds)]
    ga_runs: list[GAResult] = []
    rnd_runs: list[SearchResult] = []
    for s in seeds:
        ga = run_ga(Evaluator(index, cfg), k, s, ga_cfg)
        ga_runs.append(ga)
        rnd_runs.append(random_search(Evaluator(index, cfg), k, budget=ga.unique_evaluations, seed=s))

    runs = pd.DataFrame(
        [
            {"Yöntem": name, "Seed": r.seed, "En iyi fitness": r.best.total, "Kombinasyon": _combo_text(r.best),
             "Benzersiz değerlendirme": r.unique_evaluations, "Toplam çağrı": r.total_calls,
             "Süre (s)": r.seconds, "Optimuma fark": _gap(r.best.total, optimum)}
            for name, group in (("Genetik algoritma", ga_runs), ("Rastgele arama", rnd_runs))
            for r in group
        ]
    )
    if optimum_run:
        runs.loc[len(runs)] = {"Yöntem": "Tam arama", "Seed": None, "En iyi fitness": optimum.total,  # type: ignore[union-attr]
                               "Kombinasyon": _combo_text(optimum), "Benzersiz değerlendirme": optimum_run.unique_evaluations,  # type: ignore[arg-type]
                               "Toplam çağrı": optimum_run.total_calls, "Süre (s)": optimum_run.seconds, "Optimuma fark": 0.0}

    if not n_seeds:
        table = runs[COLUMNS].copy()
        table["En iyi fitness"] = table["En iyi fitness"].round(4)
        table["Süre (s)"] = table["Süre (s)"].round(4)
    else:
        table = _experiment_table(runs, optimum is not None)

    if optimum_run:
        alt_results, source = sorted(optimum_run.top, key=sort_key)[:5], "tam arama (gerçek ilk 5)"
    else:
        pool = {r.combo: r for run in (*ga_runs, *rnd_runs) for r in run.top}
        alt_results = sorted(pool.values(), key=sort_key)[:5]
        source = "GA ve rastgele aramada değerlendirilenler (tam arama yok)"
    alternatives = _alternatives(alt_results)

    if not note and optimum_run is None:
        note = "Tam arama uygulanmadı."
    return ComparisonResult(table, ga_runs[0], alternatives, source, optimum, note, space, runs, alt_results)


def _mean_sd(values: Sequence[float], digits: int = 4) -> str:
    values = list(values)
    sd = statistics.stdev(values) if len(values) > 1 else 0.0
    return f"{statistics.mean(values):.{digits}f} ± {sd:.{digits}f}"


def _experiment_table(runs: pd.DataFrame, has_optimum: bool) -> pd.DataFrame:
    rows = []
    for method, group in runs.groupby("Yöntem", sort=False):
        combos = Counter(group["Kombinasyon"])
        top_combo, count = combos.most_common(1)[0]
        row = {
            "Yöntem": method,
            "Tekrar": len(group),
            "En iyi fitness": _mean_sd(group["En iyi fitness"]),
            "Kombinasyon": f"{top_combo} ({count}/{len(group)})",
            "Benzersiz değerlendirme": _mean_sd(group["Benzersiz değerlendirme"], 1),
            "Toplam çağrı": _mean_sd(group["Toplam çağrı"], 1),
            "Süre (s)": _mean_sd(group["Süre (s)"]),
            "Optimuma fark": _mean_sd(group["Optimuma fark"]) if has_optimum else None,
            "Optimumu bulma oranı": f"{(group['Optimuma fark'] <= 1e-12).mean():.0%}" if has_optimum else None,
        }
        rows.append(row)
    return pd.DataFrame(rows)
