"""Fitness components on hand-built synthetic DNA (expected values computed by hand)."""

from __future__ import annotations

import itertools
import math

import pytest

from digesttwin.digest import digest
from digesttwin.exceptions import ConfigError
from digesttwin.optimize.fitness import (
    CutIndex,
    Evaluator,
    FitnessConfig,
    evaluate,
    load_fitness_config,
    score_fragments,
)
from tests.optimize_helpers import TEST_CATALOG, build_seq, random_dna

CFG = FitnessConfig()  # min 100, max 10000, target 4, ref 0.1, k 3, weights 0.4/0.3/0.1/0.2
CATALOG = ("EcoRI", "BamHI", "HindIII")

# 8000 bp poly-A. EcoRI G^AATTC and BamHI G^GATCC and HindIII A^AGCTT all cut
# after the first base of the site, so i = site start.
SEQ = build_seq(8000, {200: "GAATTC", 1200: "GAATTC", 3700: "GGATCC", 30: "AAGCTT", 80: "AAGCTT"})


def test_inserted_sites_are_the_only_cuts() -> None:
    assert [s.position for s in digest(SEQ, ["EcoRI"], False).cut_sites] == [200, 1200]
    assert [s.position for s in digest(SEQ, ["BamHI"], False).cut_sites] == [3700]
    assert [s.position for s in digest(SEQ, ["HindIII"], False).cut_sites] == [30, 80]


def test_good_combination_scores_higher_than_bad() -> None:
    # GOOD = EcoRI + BamHI: cuts 200, 1200, 3700 -> fragments 200, 1000, 2500, 4300.
    #   visible 4 (all in 100..10000) -> count = 1 - |4-4|/4 = 1
    #   log10: 2.301, 3.000, 3.398, 3.633 -> neighbour diffs 0.699, 0.398, 0.2355
    #   d_min = log10(4300/2500) = 0.2355 -> separation = min(1, 0.2355/0.1) = 1
    #   enzyme: m=2, k=3 -> 1 - 1/2 = 0.5 ; range: 4/4 visible -> 1
    #   total = (0.4*1 + 0.3*1 + 0.1*0.5 + 0.2*1) / 1.0 = 0.95
    good = evaluate([1, 1, 0], SEQ, False, CATALOG, CFG)
    assert good.fragments == (200, 1000, 2500, 4300)
    assert good.components == pytest.approx({"count": 1.0, "separation": 1.0, "enzyme": 0.5, "range": 1.0})
    assert good.d_min == pytest.approx(math.log10(4300 / 2500))
    assert good.total == pytest.approx(0.95)

    # BAD = HindIII: cuts 30, 80 -> fragments 30, 50, 7920.
    #   visible: only 7920 -> count = 1 - |1-4|/4 = 0.25 ; separation = 0 (1 visible: undefined -> 0)
    #   enzyme: m=1 -> 1 ; range = 1 - 2/3 = 1/3
    #   total = 0.4*0.25 + 0.3*0 + 0.1*1 + 0.2*(1/3) = 0.26667
    bad = evaluate([0, 0, 1], SEQ, False, CATALOG, CFG)
    assert bad.fragments == (30, 50, 7920)
    assert bad.components == pytest.approx({"count": 0.25, "separation": 0.0, "enzyme": 1.0, "range": 1 / 3})
    assert bad.total == pytest.approx(0.1 + 0.1 + 0.2 / 3)
    assert good.total > bad.total


def test_zero_visible_fragments() -> None:
    # 60 bp, EcoRI cut after 20 -> 20 + 40: nothing in 100..10000.
    seq = build_seq(60, {20: "GAATTC"})
    r = evaluate([1], seq, False, ("EcoRI",), CFG)
    assert r.visible == () and r.d_min is None
    # count = 1 - 4/4 = 0 ; separation = 0 ; enzyme = 1 ; range = 0 -> total = 0.1
    assert r.components == pytest.approx({"count": 0.0, "separation": 0.0, "enzyme": 1.0, "range": 0.0})
    assert r.total == pytest.approx(0.1)
    assert any("tanımsız" in n for n in r.notes)


def test_no_cut_gets_lowest_score_linear_and_circular() -> None:
    seq = build_seq(3000, {})
    for circular in (False, True):
        r = evaluate([1, 0, 0], seq, circular, CATALOG, CFG)
        assert r.no_cut and r.total == 0.0
        assert set(r.components.values()) == {0.0}


def test_no_enzyme_gets_lowest_score() -> None:
    r = evaluate([0, 0, 0], SEQ, False, CATALOG, CFG)
    assert r.total == 0.0 and r.no_cut


def test_identical_visible_fragments_have_zero_separation() -> None:
    r = score_fragments([500, 500, 2000], 1, True, CFG)
    assert r.components["separation"] == 0.0


def test_components_in_unit_interval_and_total_is_weighted_mean() -> None:
    seq = random_dna()
    ev = Evaluator(CutIndex(seq, False, TEST_CATALOG), CFG)
    for combo in itertools.combinations(range(10), 2):
        r = ev.evaluate_combo(combo)
        assert all(0.0 <= v <= 1.0 for v in r.components.values())
        if not r.no_cut:
            w = CFG.weights
            assert r.total == pytest.approx(sum(w[c] * r.components[c] for c in w) / sum(w.values()))


def test_fitness_uses_same_fragments_as_digest() -> None:
    seq = random_dna(3000, seed=11)
    for circular in (False, True):
        ev = Evaluator(CutIndex(seq, circular, TEST_CATALOG), CFG)
        for combo in [(0,), (1, 2), (0, 4, 9), (3, 5, 7)]:
            names = [TEST_CATALOG[j] for j in combo]
            expected = digest(seq, names, circular).fragment_lengths
            assert list(ev.evaluate_combo(combo).fragments) == expected


def test_cache_counts_unique_and_total_separately() -> None:
    ev = Evaluator(CutIndex(SEQ, False, CATALOG), CFG)
    first = ev.evaluate_bits([1, 1, 0])
    again = ev.evaluate_bits([1, 1, 0])
    same_set = ev.evaluate_combo([1, 0, 0, 1])  # duplicates and order ignored
    assert first is again is same_set
    assert ev.unique_evaluations == 1 and ev.total_calls == 3
    ev.evaluate_bits([0, 0, 1])
    assert ev.unique_evaluations == 2 and ev.total_calls == 4


def test_wrong_chromosome_length() -> None:
    with pytest.raises(ValueError):
        Evaluator(CutIndex(SEQ, False, CATALOG), CFG).evaluate_bits([1, 0])


def test_project_fitness_config_loads() -> None:
    cfg = load_fitness_config()
    assert (cfg.min_bp, cfg.max_bp, cfg.target_fragments, cfg.ref_log_diff, cfg.max_enzymes) == (100, 10000, 4, 0.1, 3)
    assert cfg.weights == {"count": 0.4, "separation": 0.3, "enzyme": 0.1, "range": 0.2}


@pytest.mark.parametrize(
    "kwargs",
    [{"min_bp": 500, "max_bp": 100}, {"target_fragments": 0}, {"ref_log_diff": 0},
     {"w_count": -1}, {"w_count": 0, "w_separation": 0, "w_enzyme": 0, "w_range": 0}, {"max_enzymes": 0}],
)
def test_invalid_config_rejected(kwargs: dict) -> None:
    with pytest.raises(ConfigError):
        FitnessConfig(**kwargs)
