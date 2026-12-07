"""ui/session.py: stale results are invalidated when inputs change."""

from __future__ import annotations

import pytest

from digesttwin.digest import digest
from ui.session import (
    DIGEST_FINGERPRINT,
    DIGEST_RESULT,
    GA,
    current_digest,
    current_result,
    digest_fingerprint,
    ga_fingerprint,
    invalidate_if_changed,
    invalidate_result,
    remember_widget,
    reset_session,
    restore_widget,
    store_digest,
    store_result,
)

SEQ = "AAAATCTAGAAAAA"


def _state_with_result(seq: str = SEQ, circular: bool = False, enzymes: tuple[str, ...] = ("XbaI",)) -> tuple[dict, str]:
    state: dict = {"other": 1}
    fp = digest_fingerprint(seq, circular, enzymes)
    store_digest(state, digest(seq, enzymes, circular), fp)
    return state, fp


def test_same_inputs_keep_result() -> None:
    state, fp = _state_with_result()
    assert invalidate_if_changed(state, digest_fingerprint(SEQ, False, ["XbaI"])) is False
    assert current_digest(state, fp) is not None


def test_enzyme_order_and_repeats_do_not_change_fingerprint() -> None:
    assert digest_fingerprint(SEQ, False, ["XbaI", "SmaI"]) == digest_fingerprint(SEQ, False, ["SmaI", "XbaI", "XbaI"])


@pytest.mark.parametrize(
    "changed",
    [
        digest_fingerprint("AAAATCTAGAAAAT", False, ["XbaI"]),  # DNA changed
        digest_fingerprint(SEQ, True, ["XbaI"]),  # topology changed
        digest_fingerprint(SEQ, False, ["XbaI", "SmaI"]),  # enzyme selection changed
        None,  # input became invalid / empty
    ],
    ids=["dna", "topoloji", "enzim", "gecersiz-girdi"],
)
def test_changed_inputs_invalidate_result(changed: str | None) -> None:
    state, _ = _state_with_result()
    assert invalidate_if_changed(state, changed) is True
    assert DIGEST_RESULT not in state and DIGEST_FINGERPRINT not in state
    assert state["other"] == 1  # unrelated keys untouched
    assert current_digest(state, changed) is None


def test_current_digest_never_returns_result_for_other_inputs() -> None:
    state, _ = _state_with_result()
    assert current_digest(state, digest_fingerprint(SEQ, True, ["XbaI"])) is None


def test_reset_session_clears_everything() -> None:
    state, _ = _state_with_result()
    reset_session(state)
    assert state == {}


# --- Module 02: optimisation result ------------------------------------------

GA_BASE = dict(sequence=SEQ, circular=False, catalog=("XbaI", "SmaI"),
               fitness_settings={"min_bp": 100, "max_bp": 10000, "max_enzymes": 3, "w_count": 0.4}, seed=0, n_seeds=None)


def _ga_state() -> tuple[dict, str]:
    state: dict = {"digest_result": "keep"}
    fp = ga_fingerprint(**GA_BASE)
    store_result(state, GA, "ga-sonucu", fp)
    return state, fp


@pytest.mark.parametrize(
    "change",
    [
        {"sequence": SEQ + "A"},
        {"circular": True},
        {"catalog": ("XbaI", "SmaI", "EcoRI")},
        {"fitness_settings": {**GA_BASE["fitness_settings"], "max_bp": 5000}},
        {"fitness_settings": {**GA_BASE["fitness_settings"], "max_enzymes": 2}},  # k
        {"fitness_settings": {**GA_BASE["fitness_settings"], "w_count": 0.5}},
        {"seed": 1},
        {"n_seeds": 10},
    ],
    ids=["dna", "topoloji", "katalog", "aralik", "k", "agirlik", "seed", "deney-modu"],
)
def test_ga_result_invalidated_by_each_dependency(change: dict) -> None:
    state, _ = _ga_state()
    new_fp = ga_fingerprint(**{**GA_BASE, **change})
    assert invalidate_result(state, GA, new_fp) is True
    assert current_result(state, GA, new_fp) is None and "ga_result" not in state
    assert state["digest_result"] == "keep"  # other results untouched


def test_ga_result_kept_when_nothing_changes() -> None:
    state, fp = _ga_state()
    assert invalidate_result(state, GA, ga_fingerprint(**GA_BASE)) is False
    assert current_result(state, GA, fp) == "ga-sonucu"


def test_ga_fingerprint_none_without_dna_or_catalog() -> None:
    assert ga_fingerprint(**{**GA_BASE, "sequence": None}) is None
    assert ga_fingerprint(**{**GA_BASE, "catalog": ()}) is None


def test_widget_persistence_restores_only_valid_values() -> None:
    state: dict = {}
    remember_widget(state, "enzymes", ["XbaI", "EcoRI"], overrides={"enzymes": "tab1_enzymes"})
    restore_widget(state, "enzymes", valid=["XbaI", "SmaI"], overrides={"enzymes": "tab1_enzymes"})
    assert state["enzymes"] == ["XbaI"]
    remember_widget(state, "topology", "Halkasal")
    restore_widget(state, "topology", valid=["Doğrusal"])
    assert "topology" not in state  # value no longer offered -> not restored
