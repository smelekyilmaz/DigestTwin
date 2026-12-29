"""GA (DEAP), exhaustive and random search, method comparison."""

from __future__ import annotations

import random
import warnings

import pytest

from digesttwin.exceptions import NoCuttingEnzymeError, SearchLimitError
from digesttwin.optimize.baselines import exhaustive_search, iter_combinations, random_search, space_size
from digesttwin.optimize.compare import compare_methods
from digesttwin.optimize.fitness import CutIndex, Evaluator, FitnessConfig
from digesttwin.optimize.ga import GAConfig, ensure_deap_classes, load_ga_config, repair, run_ga
from tests.optimize_helpers import TEST_CATALOG, random_dna

CFG = FitnessConfig()
SEQ = random_dna()  # 5000 bp synthetic, seed 7
INDEX = CutIndex(SEQ, False, TEST_CATALOG)


def _ev() -> Evaluator:
    return Evaluator(INDEX, CFG)


# --- space size / exhaustive -------------------------------------------------

@pytest.mark.parametrize(("n", "k", "size"), [(10, 3, 175), (25, 3, 2625), (40, 5, 760098), (2, 3, 3), (1, 3, 1)])
def test_space_size(n: int, k: int, size: int) -> None:
    assert space_size(n, k) == size


def test_exhaustive_evaluates_all_175_combinations() -> None:
    assert len(TEST_CATALOG) == 10
    assert len(set(iter_combinations(10, 3))) == 175
    ev = _ev()
    result = exhaustive_search(ev, k=3)
    assert result.unique_evaluations == 175 and result.total_calls == 175
    assert ev.cache == {}  # exhaustive keeps only the top results, not every evaluation
    assert len(result.top) == 5 and result.top[0] is result.best


def test_exhaustive_limit_is_a_parameter() -> None:
    with pytest.raises(SearchLimitError, match="tam arama uygulanmadı"):
        exhaustive_search(_ev(), k=3, limit=100)
    assert exhaustive_search(_ev(), k=3, limit=None).unique_evaluations == 175


# --- GA ----------------------------------------------------------------------

def test_ga_same_seed_same_result_even_with_other_random_use() -> None:
    a = run_ga(_ev(), k=3, seed=5)
    random.random(), random.shuffle(list(range(50)))  # unrelated global random use in between
    b = run_ga(_ev(), k=3, seed=5)
    assert a.best.combo == b.best.combo and a.best.total == b.best.total
    assert a.history == b.history
    assert (a.unique_evaluations, a.total_calls) == (b.unique_evaluations, b.total_calls)


def test_ga_restores_global_random_state() -> None:
    random.seed(123)
    before = random.getstate()
    run_ga(_ev(), k=3, seed=9)
    assert random.getstate() == before


@pytest.mark.parametrize("seed", [0, 1, 2, 3, 4, 99, 2**31])
def test_ga_different_seeds_run(seed: int) -> None:
    r = run_ga(_ev(), k=3, seed=seed)
    assert 1 <= r.best.n_enzymes <= 3
    assert len(r.history) == 21  # generation 0 + 20 generations
    assert all(h["best"] >= h["mean"] for h in r.history)
    assert r.unique_evaluations <= 175 and r.total_calls >= r.unique_evaluations


def test_ga_never_beats_true_optimum() -> None:
    optimum = exhaustive_search(_ev(), k=3).best
    for seed in range(5):
        assert run_ga(_ev(), k=3, seed=seed).best.total <= optimum.total + 1e-12


def test_ga_elitism_best_never_decreases() -> None:
    r = run_ga(_ev(), k=3, seed=4)
    bests = [h["best"] for h in r.history]
    assert bests == sorted(bests)


def test_ga_catalog_of_one_enzyme_and_k_larger_than_catalog() -> None:
    ev = Evaluator(CutIndex(SEQ, False, ("BamHI",)), CFG)  # BamHI cuts SEQ (2 sites)
    r = run_ga(ev, k=5, seed=1)
    assert r.best.combo == ("BamHI",) and r.k == 1
    # EcoRI does not cut SEQ: no valid combination, so the GA stops instead of recommending a non-cutter
    with pytest.raises(NoCuttingEnzymeError):
        run_ga(Evaluator(CutIndex(SEQ, False, ("EcoRI",)), CFG), k=5, seed=1)


def test_ga_two_enzyme_catalog() -> None:
    ev = Evaluator(CutIndex(SEQ, True, ("XbaI", "SmaI")), CFG)
    r = run_ga(ev, k=3, seed=1)
    assert r.unique_evaluations <= 3


def test_deap_classes_created_once_without_warnings() -> None:
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        ensure_deap_classes()
        ensure_deap_classes()


def test_project_ga_config() -> None:
    assert load_ga_config() == GAConfig(30, 20, 0.7, 0.2, None, 3, 2)


# --- repair ------------------------------------------------------------------

@pytest.mark.parametrize(
    ("bits", "k", "expected_ones"),
    [([1] * 10, 3, 3), ([0] * 10, 3, 1), ([1, 1, 0, 0], 1, 1), ([0], 3, 1), ([1], 5, 1), ([1, 1], 5, 2), ([1, 0, 1], 2, 2)],
)
def test_repair_bounds(bits: list[int], k: int, expected_ones: int) -> None:
    bits = list(bits)
    repair(bits, k, random.Random(0))
    assert sum(bits) == expected_ones
    assert 1 <= sum(bits) <= max(1, min(k, len(bits)))


def test_repair_is_seed_dependent_and_reproducible() -> None:
    a, b = [1] * 10, [1] * 10
    repair(a, 3, random.Random(42))
    repair(b, 3, random.Random(42))
    assert a == b


# --- random search -----------------------------------------------------------

def test_random_search_same_seed_same_result_and_no_global_effect() -> None:
    random.seed(1)
    before = random.getstate()
    a = random_search(_ev(), k=3, budget=40, seed=3)
    b = random_search(_ev(), k=3, budget=40, seed=3)
    assert random.getstate() == before
    assert a.best.combo == b.best.combo and a.unique_evaluations == 40 == a.total_calls
    assert a.method == "Rastgele arama"


def test_random_search_budget_capped_by_space() -> None:
    r = random_search(_ev(), k=3, budget=10_000, seed=0)
    assert r.unique_evaluations == 175


# --- comparison --------------------------------------------------------------

def test_compare_methods_single_mode() -> None:
    res = compare_methods(SEQ, False, TEST_CATALOG, CFG, seed=0)
    table = res.table.set_index("Yöntem")
    assert list(table.index) == ["Genetik algoritma", "Rastgele arama", "Tam arama"]
    ga_unique = table.loc["Genetik algoritma", "Benzersiz değerlendirme"]
    assert table.loc["Rastgele arama", "Benzersiz değerlendirme"] == ga_unique  # same budget
    assert table.loc["Tam arama", "Benzersiz değerlendirme"] == 175
    assert (table["Optimuma fark"] >= -1e-12).all()
    assert table.loc["Tam arama", "Optimuma fark"] == 0
    assert len(res.alternatives) == 5 and "tam arama" in res.alternatives_source
    assert list(res.alternatives["Fitness"]) == sorted(res.alternatives["Fitness"], reverse=True)
    assert res.space == 175 and res.optimum is not None


def test_compare_methods_experiment_mode() -> None:
    res = compare_methods(SEQ, False, TEST_CATALOG, CFG, seed=0, n_seeds=3)
    table = res.table.set_index("Yöntem")
    assert table.loc["Genetik algoritma", "Tekrar"] == 3
    assert "±" in table.loc["Genetik algoritma", "En iyi fitness"]
    assert table.loc["Genetik algoritma", "Optimumu bulma oranı"].endswith("%")
    assert len(res.runs) == 3 + 3 + 1


def test_compare_methods_without_exhaustive() -> None:
    res = compare_methods(SEQ, False, TEST_CATALOG, CFG, seed=0, exhaustive_limit=10)
    assert res.optimum is None and "tam arama uygulanmadı" in res.exhaustive_note
    assert "Tam arama" not in set(res.table["Yöntem"])
    assert res.table["Optimuma fark"].isna().all()
    assert "tam arama yok" in res.alternatives_source


def test_ga_config_validation() -> None:
    from digesttwin.exceptions import ConfigError

    with pytest.raises(ConfigError):
        GAConfig(population=1)
    with pytest.raises(ConfigError):
        GAConfig(elite=30)
