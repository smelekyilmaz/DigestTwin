"""ui/session.py: stale results are invalidated when inputs change."""

from __future__ import annotations

import pytest

from digesttwin.digest import digest
from ui.session import (
    DIGEST_FINGERPRINT,
    DIGEST_RESULT,
    current_digest,
    digest_fingerprint,
    invalidate_if_changed,
    reset_session,
    store_digest,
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
