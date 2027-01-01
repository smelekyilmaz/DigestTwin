"""Candidate gel lanes built from the current, valid results of Modules 01 and 02.

A lane id carries the fingerprint of the result it comes from
("digest:<fp>", "ga:<fp>:best", "ga:<fp>:alt<i>"). When that result changes or
is invalidated, the id disappears from the candidates and the lane is dropped
from the gel selection. Works on any MutableMapping (session state or dict).
"""

from __future__ import annotations

from collections.abc import MutableMapping
from dataclasses import dataclass
from typing import Any

from digesttwin.gel.virtual_gel import NOTE_UNCUT_CIRCULAR, SOURCE_ALTERNATIVE, SOURCE_DIGEST, SOURCE_GA, Lane
from ui.session import (
    DNA_CIRCULAR,
    DNA_RECORD,
    GA_FINGERPRINT,
    GA_RESULT,
    TAB1_ENZYMES,
    current_digest,
    digest_fingerprint,
    invalidate_dna_dependents,
)

GEL_PRIMARY_SEEN = "p_gel_primary_seen"  # default lanes already offered once
GEL_LANES_PERSIST = "p_gel_lanes"  # persistent copy of the lane multiselect ("gel_lanes")
GEL_LANES_WIDGET = "gel_lanes"
NAV_KEY = "nav_module"
MODULE_GEL_LABEL = "03 Sanal Jel"
MAX_LANES = 10


@dataclass(frozen=True)
class LaneCandidate:
    id: str
    lane: Lane
    primary: bool  # selected by default (Module 01 result, GA recommendation)


def _current_digest_fp(state: MutableMapping[str, Any]) -> str | None:
    record = state.get(DNA_RECORD)
    return digest_fingerprint(record.sequence if record is not None else None,
                              bool(state.get(DNA_CIRCULAR, False)), state.get(TAB1_ENZYMES) or [])


def digest_lane_id(state: MutableMapping[str, Any]) -> str | None:
    fp = _current_digest_fp(state)
    return f"digest:{fp[:12]}" if fp and current_digest(state, fp) is not None else None


def ga_best_lane_id(state: MutableMapping[str, Any]) -> str | None:
    fp = state.get(GA_FINGERPRINT)
    return f"ga:{fp[:12]}:best" if fp and state.get(GA_RESULT) is not None else None


def _note(no_cut: bool, circular: bool) -> str | None:
    return NOTE_UNCUT_CIRCULAR if (no_cut and circular) else None


# lane names on the virtual gel and in its lane picker (the lane ids/keys do not change)
DIGEST_LANE_PREFIX = "Seçimin: "
GA_LANE_PREFIX = "Öneri: "


def build_candidates(state: MutableMapping[str, Any]) -> dict[str, LaneCandidate]:
    """Lanes available for the gel, from valid results only."""
    invalidate_dna_dependents(state)
    circular = bool(state.get(DNA_CIRCULAR, False))
    out: dict[str, LaneCandidate] = {}

    fp = _current_digest_fp(state)
    digest = current_digest(state, fp)
    if digest is not None and fp:
        enz = tuple(digest.enzymes)
        out[f"digest:{fp[:12]}"] = LaneCandidate(
            f"digest:{fp[:12]}",
            Lane(f"{DIGEST_LANE_PREFIX}{' + '.join(enz)}", tuple(digest.fragment_lengths), SOURCE_DIGEST, enz,
                 _note(not digest.cut_sites, digest.circular)),
            True,
        )

    res, ga_fp = state.get(GA_RESULT), state.get(GA_FINGERPRINT)
    if res is not None and ga_fp:
        best = res.ga.best
        out[f"ga:{ga_fp[:12]}:best"] = LaneCandidate(
            f"ga:{ga_fp[:12]}:best",
            Lane(f"{GA_LANE_PREFIX}{' + '.join(best.combo)}", tuple(best.fragments), SOURCE_GA, best.combo, _note(best.no_cut, circular)),
            True,
        )
        for i, alt in enumerate(getattr(res, "alternative_results", []) or [], start=1):
            if alt.combo == best.combo:
                continue
            lane_id = f"ga:{ga_fp[:12]}:alt{i}"
            out[lane_id] = LaneCandidate(
                lane_id,
                Lane(f"Alt {i}: {' + '.join(alt.combo)}", tuple(alt.fragments), SOURCE_ALTERNATIVE, alt.combo,
                     _note(alt.no_cut, circular)),
                False,
            )
    return out


def with_new_primaries(state: MutableMapping[str, Any], candidates: dict[str, LaneCandidate],
                       selected: list[str] | None) -> list[str]:
    """Gel selection plus every default lane (Module 01 result, GA recommendation) not offered before.

    A default lane the user removed is not added again; a new result (new id) is selected once by default.
    """
    seen = set(state.get(GEL_PRIMARY_SEEN) or ())
    ids = list(selected or [])
    for cid, cand in candidates.items():
        if cand.primary and cid not in seen and cid not in ids:
            ids.append(cid)
    state[GEL_PRIMARY_SEEN] = sorted(seen | {cid for cid, c in candidates.items() if c.primary})
    return ids


def send_to_gel(state: MutableMapping[str, Any], lane_id: str | None) -> None:
    """Button callback: add the lane to the gel selection and switch to Module 03."""
    if not lane_id:
        return
    ids = with_new_primaries(state, build_candidates(state), state.get(GEL_LANES_PERSIST))
    if lane_id not in ids:
        ids.append(lane_id)
    state[GEL_LANES_PERSIST] = ids[-MAX_LANES:]
    state.pop(GEL_LANES_WIDGET, None)  # Module 03 widget re-seeds from the persistent list
    state[NAV_KEY] = MODULE_GEL_LABEL


def current_gel_lanes(state: MutableMapping[str, Any]) -> list[Lane]:
    """Lanes currently selected in Module 03 (valid results only, in Module 03 order and names)."""
    candidates = build_candidates(state)
    ids = [i for i in (state.get(GEL_LANES_PERSIST) or []) if i in candidates]
    meta = state.get("p_gel_meta") or {}
    pos = {i: n for n, i in enumerate(ids)}
    ids = sorted(ids, key=lambda i: (int(meta.get(i, {}).get("Sıra", pos[i] + 1)), pos[i]))
    return [Lane(meta.get(i, {}).get("Şerit adı", candidates[i].lane.name), candidates[i].lane.fragments,
                 candidates[i].lane.source, candidates[i].lane.enzymes, candidates[i].lane.note) for i in ids]
