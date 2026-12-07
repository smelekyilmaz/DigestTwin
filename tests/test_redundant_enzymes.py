"""Redundant enzymes: add no new cut -> never recommended, never in the top-5 list."""

from __future__ import annotations

import itertools

import pytest

from digesttwin.optimize.baselines import exhaustive_search, random_search
from digesttwin.optimize.compare import compare_methods
from digesttwin.optimize.fitness import CutIndex, Evaluator, FitnessConfig
from digesttwin.optimize.ga import run_ga
from tests.optimize_helpers import TEST_CATALOG, build_seq, random_dna

CFG = FitnessConfig()
SEQ = random_dna()  # 5000 bp synthetic (seed 7): EcoRI has no site, HindIII cuts


def _idx(catalog: tuple[str, ...], *names: str) -> list[int]:
    return [catalog.index(n) for n in names]


def test_ecori_hindiii_example() -> None:
    index = CutIndex(SEQ, False, TEST_CATALOG)
    assert "EcoRI" in index.non_cutting and "HindIII" not in index.non_cutting
    ev = Evaluator(index, CFG)
    pair = ev.evaluate_combo(_idx(TEST_CATALOG, "EcoRI", "HindIII"))
    alone = ev.evaluate_combo(_idx(TEST_CATALOG, "HindIII"))
    assert pair.redundant_enzymes == ("EcoRI",)
    assert pair.fragments == alone.fragments  # EcoRI adds no cut
    assert pair.total <= alone.total
    assert any("Gereksiz enzim" in n for n in pair.notes)
    assert not alone.is_redundant


def test_acc65i_asp718i_cut_at_the_same_position() -> None:
    # GGTACC at 101-106 and 2001-2006; Acc65I and Asp718I both G^GTACC -> cuts 101 and 2001.
    # KpnI GGTAC^C cuts the same sites at 105 and 2005 -> new cuts, not redundant.
    catalog = ("Acc65I", "Asp718I", "KpnI")
    seq = build_seq(4000, {101: "GGTACC", 2001: "GGTACC"})
    index = CutIndex(seq, False, catalog)
    assert index.positions[0] == index.positions[1] == frozenset({101, 2001})
    ev = Evaluator(index, CFG)

    pair = ev.evaluate_combo([0, 1])
    single = ev.evaluate_combo([0])
    assert set(pair.redundant_enzymes) == {"Acc65I", "Asp718I"}  # each one is removable
    assert index.reduce([0, 1]) == (0,)  # removed one at a time: the first one is kept
    assert pair.fragments == single.fragments and pair.total <= single.total

    with_kpni = ev.evaluate_combo([0, 2])
    assert with_kpni.redundant_enzymes == ()
    assert with_kpni.fragments != single.fragments


def test_redundant_never_scores_higher_than_reduced_version() -> None:
    # Every combination of the test catalogue, with several weight settings (incl. w_enzyme = 0).
    for cfg in (CFG, FitnessConfig(w_enzyme=0.0), FitnessConfig(w_count=0, w_separation=0, w_range=0, w_enzyme=1)):
        index = CutIndex(SEQ, False, TEST_CATALOG)
        ev = Evaluator(index, cfg)
        for m in (2, 3):
            for combo in itertools.combinations(range(10), m):
                r = ev.evaluate_combo(combo)
                if r.is_redundant:
                    reduced = ev.evaluate_combo(index.reduce(combo))
                    assert not reduced.is_redundant or reduced.no_cut
                    assert r.total <= reduced.total + 1e-12


@pytest.mark.parametrize("method", ["exhaustive", "ga", "random"])
def test_top5_and_best_never_contain_redundant(method: str) -> None:
    ev = Evaluator(CutIndex(SEQ, False, TEST_CATALOG), CFG)
    if method == "exhaustive":
        result = exhaustive_search(ev, k=3)
        assert result.unique_evaluations == 175  # still evaluated (counted), only not ranked
    elif method == "ga":
        result = run_ga(ev, k=3, seed=0)
    else:
        result = random_search(ev, k=3, budget=60, seed=0)
    assert not result.best.is_redundant
    assert result.top and all(not r.is_redundant for r in result.top)
    assert all("EcoRI" not in r.combo for r in result.top)  # EcoRI never cuts this DNA


def test_alternatives_table_has_no_redundant_combination() -> None:
    res = compare_methods(SEQ, False, TEST_CATALOG, CFG, seed=0)
    assert not res.ga.best.is_redundant
    assert not any("EcoRI" in c for c in res.alternatives["Kombinasyon"])
    # Optimum value is unchanged by the rule (redundant combos never beat their reduction).
    ev = Evaluator(CutIndex(SEQ, False, TEST_CATALOG), CFG)
    all_best = max(ev.evaluate_combo(c, store=False).total for c in itertools.chain.from_iterable(
        itertools.combinations(range(10), m) for m in (1, 2, 3)))
    assert res.optimum is not None and res.optimum.total == pytest.approx(all_best)


def test_best_falls_back_to_reduced_combination() -> None:
    # Only a redundant pair evaluated -> best() evaluates its reduced version.
    catalog = ("Acc65I", "Asp718I")
    ev = Evaluator(CutIndex(build_seq(3000, {500: "GGTACC"}), False, catalog), CFG)
    ev.evaluate_combo([0, 1])
    best = ev.best()[0]
    assert best.combo == ("Acc65I",) and not best.is_redundant
