"""Module 03 session logic: gel fingerprint, lane candidates, DNA-dependent invalidation."""

from __future__ import annotations

from digesttwin.digest import digest
from digesttwin.gel.virtual_gel import NOTE_UNCUT_CIRCULAR, SOURCE_DIGEST
from digesttwin.models import SequenceRecord
from ui.gel_lanes import GEL_LANES_PERSIST, GEL_LANES_WIDGET, NAV_KEY, build_candidates, digest_lane_id, send_to_gel
from ui.session import (
    DNA_CIRCULAR,
    DNA_RECORD,
    GA_DNA_FP,
    GA_FINGERPRINT,
    GA_RESULT,
    TAB1_ENZYMES,
    digest_fingerprint,
    dna_fingerprint,
    gel_fingerprint,
    invalidate_dna_dependents,
    store_digest,
)

SEQ = "AAAATCTAGAAAAA"
LANES = [{"id": "digest:x", "name": "01", "fragments": [5, 9], "note": None}]
LADDER = {"name": "L", "bands": [1000, 100]}
MODEL = {"d_top": 0.08, "d_bottom": 0.92, "threshold": 0.02, "visible_range": [100, 10000]}


def _record(seq: str = SEQ) -> SequenceRecord:
    return SequenceRecord("test", seq, "kullanıcı girdisi")


def _digest_state(seq: str = SEQ, circular: bool = False, enzymes: tuple[str, ...] = ("XbaI",)) -> dict:
    state: dict = {DNA_RECORD: _record(seq), DNA_CIRCULAR: circular, TAB1_ENZYMES: list(enzymes)}
    store_digest(state, digest(seq, enzymes, circular), digest_fingerprint(seq, circular, enzymes))
    return state


def test_gel_fingerprint_depends_on_lanes_ladder_and_model() -> None:
    base = gel_fingerprint(LANES, LADDER, MODEL)
    assert base == gel_fingerprint(LANES, LADDER, dict(MODEL))
    assert gel_fingerprint(LANES, None, MODEL) != base
    assert gel_fingerprint([{**LANES[0], "fragments": [14]}], LADDER, MODEL) != base
    assert gel_fingerprint([{**LANES[0], "name": "yeni ad"}], LADDER, MODEL) != base
    assert gel_fingerprint(LANES, LADDER, {**MODEL, "threshold": 0.03}) != base
    assert gel_fingerprint(LANES, LADDER, {**MODEL, "visible_range": [200, 10000]}) != base
    assert gel_fingerprint([], None, MODEL) is None


def test_gel_fingerprint_depends_on_lane_order() -> None:
    two = [LANES[0], {"id": "ga:y:best", "name": "GA", "fragments": [14], "note": None}]
    assert gel_fingerprint(two, None, MODEL) != gel_fingerprint(list(reversed(two)), None, MODEL)


def test_digest_lane_candidate_and_send_to_gel() -> None:
    state = _digest_state()
    lane_id = digest_lane_id(state)
    candidates = build_candidates(state)
    assert list(candidates) == [lane_id]
    lane = candidates[lane_id].lane
    assert lane.fragments == (5, 9) and lane.source == SOURCE_DIGEST and lane.enzymes == ("XbaI",)
    state[GEL_LANES_WIDGET] = []
    send_to_gel(state, lane_id)
    send_to_gel(state, lane_id)  # no duplicates
    assert state[GEL_LANES_PERSIST] == [lane_id]
    assert GEL_LANES_WIDGET not in state and state[NAV_KEY] == "03 Sanal Jel"


def test_changed_digest_inputs_remove_lane_candidate() -> None:
    state = _digest_state()
    old = digest_lane_id(state)
    state[TAB1_ENZYMES] = ["SmaI"]  # selection changed, digest not re-run
    assert digest_lane_id(state) is None
    assert old not in build_candidates(state)


def test_uncut_circular_lane_has_note() -> None:
    state = _digest_state(circular=True, enzymes=("SmaI",))
    (candidate,) = build_candidates(state).values()
    assert candidate.lane.fragments == () and candidate.lane.note == NOTE_UNCUT_CIRCULAR


def test_ga_result_removed_when_module_01_dna_changes() -> None:
    state = {DNA_RECORD: _record(), DNA_CIRCULAR: False, GA_RESULT: object(), GA_FINGERPRINT: "f",
             GA_DNA_FP: dna_fingerprint(SEQ, False)}
    assert invalidate_dna_dependents(state) is False and GA_RESULT in state
    state[DNA_CIRCULAR] = True  # topology changed
    assert invalidate_dna_dependents(state) is True
    assert GA_RESULT not in state and GA_FINGERPRINT not in state and GA_DNA_FP not in state


def test_ga_result_removed_when_dna_cleared() -> None:
    state = {DNA_RECORD: None, DNA_CIRCULAR: False, GA_RESULT: object(), GA_FINGERPRINT: "f",
             GA_DNA_FP: dna_fingerprint(SEQ, False)}
    assert invalidate_dna_dependents(state) is True and GA_RESULT not in state
