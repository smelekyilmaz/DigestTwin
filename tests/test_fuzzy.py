"""Fuzzy score: membership functions, boundaries, categories, coverage, simple baseline."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from digesttwin.compare.fuzzy import (
    FuzzyInputs,
    category_for,
    fuzzy_score,
    inputs_from,
    load_fuzzy_config,
    simple_threshold_score,
    trapmf,
    trimf,
)
from digesttwin.exceptions import ConfigError

CFG = load_fuzzy_config()


def test_config_is_labelled_as_model_choice() -> None:
    assert CFG.source == "Model tercihi — doğrulanmış eşik değil"
    assert CFG.tolerance_pct == 10.0


def test_triangle_and_trapezoid_values() -> None:
    assert trimf([0.4, 0.65, 0.9, 0.525], 0.4, 0.65, 0.9).tolist() == pytest.approx([0, 1, 0, 0.5])
    assert trapmf([0, 0.4, 0.5, 0.6, 0.7], 0, 0, 0.4, 0.6).tolist() == pytest.approx([1, 1, 0.5, 0, 0])
    assert trapmf([0, 0.5, 1, 2], 0, 0, 0, 1).tolist() == pytest.approx([1, 0.5, 0, 0])  # vertical left edge
    assert trapmf([0.75, 0.9, 1.0], 0.75, 0.9, 1, 1).tolist() == pytest.approx([0, 1, 1])  # vertical right edge


def test_perfect_and_worst_inputs_are_rescaled_to_100_and_0() -> None:
    best = fuzzy_score(FuzzyInputs(1.0, 0.0, 0), CFG)
    assert best.category == "çok iyi uyum" and best.score == pytest.approx(100.0)
    assert best.raw_score == pytest.approx(92.6, abs=0.2)  # raw centroid is kept
    assert [r[0] for r in best.fired] == ["F1"]
    worst = fuzzy_score(FuzzyInputs(0.0, 20.0, 10), CFG)
    assert worst.category == "zayıf uyum" and worst.score == pytest.approx(0.0)
    assert worst.raw_score > 0


def test_rescale_formula() -> None:
    lo, hi = CFG.centroid_bounds
    assert lo == pytest.approx(17.7, abs=0.3) and hi == pytest.approx(92.6, abs=0.3)
    assert CFG.rescale(lo) == 0 and CFG.rescale(hi) == 100
    assert CFG.rescale((lo + hi) / 2) == pytest.approx(50)
    assert CFG.rescale(0) == 0 and CFG.rescale(100) == 100  # clipped
    raws = [fuzzy_score(FuzzyInputs(1.0, e, 0), CFG) for e in (0, 5, 10, 15, 20)]
    assert all(r.score == pytest.approx(CFG.rescale(r.raw_score)) for r in raws)


def test_score_decreases_with_error_and_missing() -> None:
    scores = [fuzzy_score(FuzzyInputs(1.0, e, 0), CFG).score for e in (0, 4, 8, 12, 16)]
    assert all(a >= b for a, b in zip(scores, scores[1:]))
    scores = [fuzzy_score(FuzzyInputs(r, 1.0, 0), CFG).score for r in (1.0, 0.8, 0.6, 0.4, 0.2)]
    assert all(a >= b for a, b in zip(scores, scores[1:]))


def test_every_input_combination_produces_a_score() -> None:
    for r in np.linspace(0, 1, 11):
        for e in np.linspace(0, 20, 11):
            for x in (0, 1, 2, 3, 5, 10):
                assert fuzzy_score(FuzzyInputs(r, e, x), CFG).score is not None, (r, e, x)


def test_category_boundaries() -> None:
    assert category_for(85.0, CFG) == "çok iyi uyum" and category_for(84.99, CFG) == "iyi uyum"
    assert category_for(65.0, CFG) == "iyi uyum" and category_for(40.0, CFG) == "orta uyum"
    assert category_for(39.99, CFG) == "zayıf uyum"


def test_inputs_clamped_and_missing_error() -> None:
    inputs = inputs_from(0.0, None, 0, CFG)
    assert inputs.error_pct == 20.0 and inputs.notes
    assert fuzzy_score(FuzzyInputs(1.0, 500.0, 50), CFG).score is not None  # values above the universe are clamped


def test_simple_threshold_baseline() -> None:
    assert simple_threshold_score(FuzzyInputs(1.0, 2.0, 0), CFG) == 100
    assert simple_threshold_score(FuzzyInputs(0.7, 8.0, 3), CFG) == 50
    assert simple_threshold_score(FuzzyInputs(0.3, 2.0, 0), CFG) == 0


def test_invalid_config(tmp_path: Path) -> None:
    text = (Path(__file__).resolve().parents[1] / "config" / "fuzzy.yaml").read_text(encoding="utf-8")
    bad = tmp_path / "f.yaml"
    bad.write_text(text.replace("tri: [0.4, 0.65, 0.9]", "tri: [0.9, 0.65, 0.4]"), encoding="utf-8")
    with pytest.raises(ConfigError):
        load_fuzzy_config(bad)
    bad.write_text(text.replace("then: zayif}", "then: yok_boyle}"), encoding="utf-8")
    with pytest.raises(ConfigError):
        load_fuzzy_config(bad)
