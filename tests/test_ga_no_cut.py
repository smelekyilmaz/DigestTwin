"""Module 02 when no catalogue enzyme cuts the DNA (e.g. the short exhibition PCR products).

GA, random search and exhaustive search all stop with NoCuttingEnzymeError (no valid combination exists), and
the screen shows a calm note instead of crashing; a result for the previous DNA is not shown.
"""

from __future__ import annotations

from pathlib import Path

import pytest
from streamlit.testing.v1 import AppTest

from digesttwin.enzymes import load_catalog
from digesttwin.exceptions import NoCuttingEnzymeError
from digesttwin.optimize.baselines import exhaustive_search, random_search
from digesttwin.optimize.compare import compare_methods
from digesttwin.optimize.fitness import CutIndex, Evaluator, load_fitness_config, no_cut_message
from digesttwin.optimize.ga import load_ga_config, run_ga
from digesttwin.sequence_io import load_registered, load_sequence_registry
from tests.nav import goto_index, open_module_01
from ui.tab2 import default_fitness

APP = str(Path(__file__).resolve().parents[1] / "app.py")
REGISTRY = Path(__file__).resolve().parents[1] / "data" / "sequences" / "sequences.yaml"
NO_CUT_SEQ = "A" * 60  # no catalogue site
CUT_SEQ = "AAAATCTAGAAAAAAAAAAAAAAACCCGGGAAAAAAAAAA"  # XbaI and SmaI sites


def _evaluator(seq: str) -> Evaluator:
    catalog = tuple(load_catalog().names)
    return Evaluator(CutIndex(seq, False, catalog), default_fitness(len(catalog), load_fitness_config()))


@pytest.mark.parametrize("k", [1, 2, 3])
def test_every_method_reports_no_valid_combination(k: int) -> None:
    with pytest.raises(NoCuttingEnzymeError, match="hiçbiri bu DNA'yı kesmiyor"):
        exhaustive_search(_evaluator(NO_CUT_SEQ), k)
    with pytest.raises(NoCuttingEnzymeError):
        random_search(_evaluator(NO_CUT_SEQ), k, budget=10, seed=0)
    with pytest.raises(NoCuttingEnzymeError):
        run_ga(_evaluator(NO_CUT_SEQ), k, 0, load_ga_config())


def test_a_dna_that_is_cut_still_gets_a_result() -> None:
    assert exhaustive_search(_evaluator(CUT_SEQ), 3).best.combo
    assert random_search(_evaluator(CUT_SEQ), 3, budget=10, seed=0).best.combo


def test_akr1c3_product_has_no_recommendation() -> None:
    entry = next(e for e in load_sequence_registry(REGISTRY) if e.name == "AKR1C3 AleI, C tipi (kesilir)")
    seq = load_registered(entry).sequence
    catalog = tuple(load_catalog().names)
    cfg = default_fitness(len(catalog), load_fitness_config())
    with pytest.raises(NoCuttingEnzymeError):
        compare_methods(seq, False, catalog, cfg, 0, load_ga_config())


def test_screen_shows_a_calm_note_and_no_old_result() -> None:
    # arayuz-sade: the method comparison table left the screen; the GA result is recognised by its score card
    at = open_module_01(APP, timeout=60)
    at.text_area(key="dna_text").input(CUT_SEQ).run(timeout=60)
    at = goto_index(at, 1, timeout=60)
    at.button(key="run_ga").click().run(timeout=60)
    assert any("Bileşen" in df.value.columns for df in at.dataframe)  # a result for the first DNA
    at = goto_index(at, 0, timeout=60)
    at.text_area(key="dna_text").input(NO_CUT_SEQ).run(timeout=60)
    at = goto_index(at, 1, timeout=60)
    n = len(load_catalog().names)
    assert not any("Bileşen" in df.value.columns for df in at.dataframe)  # the old result is gone
    assert no_cut_message(n) in [i.value for i in at.info]
    at.button(key="run_ga").click().run(timeout=60)  # pressing the button does not crash
    assert not at.exception, [e.value for e in at.exception]
    assert no_cut_message(n) in [i.value for i in at.info]
    assert not any("Bileşen" in df.value.columns for df in at.dataframe)
    assert not at.error
