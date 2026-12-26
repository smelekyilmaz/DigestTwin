"""Central session state and invalidation of stale results.

Every stored result keeps a fingerprint of the inputs it was computed from.
When the current inputs produce a different fingerprint, the result and
everything that depends on it are deleted, so an outdated result is never
shown as if it were valid.

Results and their inputs:
* digest (Module 01): DNA, topology, enzyme selection
* ga     (Module 02): DNA, topology, catalogue, fitness settings (incl. k), seed, experiment mode
* gel    (Module 03): ordered lane contents, ladder, gel model settings (not visual settings)
* realgel (Module 04): image content (SHA-256), preprocessing, lane and band lists (incl. manual
  edits), ladder, ladder mapping, calibration method, label file
* comparison (Module 05): expected source (digest or GA result fingerprint), realgel fingerprint,
  observed lane, tolerance. Deleted together with the digest, GA or realgel result it used.

The GA result also stores the DNA fingerprint it was computed on
(ga_dna_fp); invalidate_dna_dependents() removes it as soon as the Module 01
DNA or topology changes, even if Module 02 is not opened in between.

Functions take any MutableMapping (st.session_state in the app, a dict in
tests), so this module does not need Streamlit to be tested.
"""

from __future__ import annotations

import hashlib
import json
from collections.abc import Iterable, Mapping, MutableMapping, Sequence
from typing import Any

from digesttwin.models import DigestResult

# Module 01 inputs shared with other modules (not widget keys, so they survive
# navigation). Written by ui/tab1.py on every run.
DNA_RECORD = "dna_record"  # SequenceRecord | None (None = no valid DNA)
DNA_CIRCULAR = "dna_circular"  # bool
DNA_SOURCE = "dna_source_value"  # models.DNA_SOURCE_* (Module 01 "DNA kaynağı"; read by the comparison)
TAB1_ENZYMES = "tab1_enzymes"  # list[str]; Module 02 "apply" writes here

DIGEST = "digest"
GA = "ga"
DIGEST_RESULT = "digest_result"
DIGEST_FINGERPRINT = "digest_fingerprint"
GA_RESULT = "ga_result"
GA_FINGERPRINT = "ga_fingerprint"
GA_DNA_FP = "ga_dna_fp"
GEL = "gel"
GEL_RESULT = "gel_result"
GEL_FINGERPRINT = "gel_fingerprint"
REALGEL = "realgel"
REALGEL_RESULT = "realgel_result"
REALGEL_FINGERPRINT = "realgel_fingerprint"
REALGEL_MASK = "realgel_mask"  # {"fp": realgel fingerprint, "mask": model band mask} (report drawing only)
COMPARISON = "comparison"
COMPARISON_RESULT = "comparison_result"
COMPARISON_FINGERPRINT = "comparison_fingerprint"
_COMPARISON_KEYS = (COMPARISON_RESULT, COMPARISON_FINGERPRINT)

# Keys deleted together when a result's inputs change. Later stages (virtual
# gel, comparison) add their dependent result keys here.
DEPENDENT_KEYS: dict[str, tuple[str, ...]] = {
    DIGEST: (DIGEST_RESULT, DIGEST_FINGERPRINT, *_COMPARISON_KEYS),
    GA: (GA_RESULT, GA_FINGERPRINT, GA_DNA_FP, *_COMPARISON_KEYS),
    GEL: (GEL_RESULT, GEL_FINGERPRINT),
    REALGEL: (REALGEL_RESULT, REALGEL_FINGERPRINT, REALGEL_MASK, *_COMPARISON_KEYS),
    COMPARISON: _COMPARISON_KEYS,
}
DIGEST_DEPENDENT_KEYS = DEPENDENT_KEYS[DIGEST]


def _hash(payload: object) -> str:
    text = json.dumps(payload, sort_keys=True, ensure_ascii=False, default=str)
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


# --- generic result storage --------------------------------------------------

def invalidate_result(state: MutableMapping[str, Any], name: str, current: str | None) -> bool:
    """Delete result ``name`` (and its dependents) if its inputs differ from ``current``."""
    result_key, fp_key = f"{name}_result", f"{name}_fingerprint"
    if result_key in state and (current is None or state.get(fp_key) != current):
        for key in DEPENDENT_KEYS.get(name, (result_key, fp_key)):
            state.pop(key, None)
        return True
    return False


def store_result(state: MutableMapping[str, Any], name: str, result: Any, fingerprint: str) -> None:
    state[f"{name}_result"] = result
    state[f"{name}_fingerprint"] = fingerprint


def current_result(state: MutableMapping[str, Any], name: str, current: str | None) -> Any:
    """Return the stored result only if it belongs to the current inputs."""
    if current is not None and state.get(f"{name}_fingerprint") == current:
        return state.get(f"{name}_result")
    return None


# --- Module 01: digest -------------------------------------------------------

def digest_fingerprint(sequence: str | None, circular: bool, enzymes: Iterable[str]) -> str | None:
    """Fingerprint of the digest inputs; None when there is no valid input."""
    names = sorted(set(enzymes))
    if not sequence or not names:
        return None
    payload = f"{sequence}|{'circular' if circular else 'linear'}|{','.join(names)}"
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()


def invalidate_if_changed(state: MutableMapping[str, Any], current: str | None) -> bool:
    """Delete digest results whose inputs differ from ``current``."""
    return invalidate_result(state, DIGEST, current)


def store_digest(state: MutableMapping[str, Any], result: DigestResult, fingerprint: str) -> None:
    store_result(state, DIGEST, result, fingerprint)


def current_digest(state: MutableMapping[str, Any], current: str | None) -> DigestResult | None:
    return current_result(state, DIGEST, current)


# --- Module 02: optimisation -------------------------------------------------

def ga_fingerprint(
    sequence: str | None,
    circular: bool,
    catalog: Sequence[str],
    fitness_settings: Mapping[str, Any],
    seed: int,
    n_seeds: int | None,
) -> str | None:
    """Fingerprint of the optimisation inputs (k is part of fitness_settings)."""
    if not sequence or not catalog:
        return None
    return _hash({
        "seq": hashlib.sha256(sequence.encode()).hexdigest(),
        "circular": circular,
        "catalog": list(catalog),
        "fitness": dict(fitness_settings),
        "seed": seed,
        "n_seeds": n_seeds,
    })


def dna_fingerprint(sequence: str | None, circular: bool) -> str | None:
    if not sequence:
        return None
    return hashlib.sha256(f"{sequence}|{'circular' if circular else 'linear'}".encode()).hexdigest()


def invalidate_dna_dependents(state: MutableMapping[str, Any]) -> bool:
    """Remove the GA result if the current Module 01 DNA/topology differs from the one it used."""
    if GA_RESULT not in state:
        return False
    record = state.get(DNA_RECORD)
    current = dna_fingerprint(record.sequence if record is not None else None, bool(state.get(DNA_CIRCULAR, False)))
    if current is None or state.get(GA_DNA_FP) != current:
        return invalidate_result(state, GA, None)
    return False


# --- Module 03: virtual gel --------------------------------------------------

def gel_fingerprint(lanes: Sequence[Mapping[str, Any]], ladder: Mapping[str, Any] | None,
                    model: Mapping[str, Any]) -> str | None:
    """Fingerprint of ordered lane contents, ladder and model settings (visual settings excluded)."""
    if not lanes and ladder is None:
        return None
    return _hash({"lanes": list(lanes), "ladder": ladder, "model": dict(model)})


def payload_fingerprint(payload: object) -> str:
    """SHA-256 of any JSON-serialisable payload (used by Modules 04 and 05)."""
    return _hash(payload)


# --- widget persistence ------------------------------------------------------

def persist_key(widget_key: str, overrides: Mapping[str, str] | None = None) -> str:
    return (overrides or {}).get(widget_key, f"p_{widget_key}")


def restore_widget(state: MutableMapping[str, Any], widget_key: str, valid: Sequence[Any] | None = None,
                   overrides: Mapping[str, str] | None = None) -> None:
    """Re-seed a widget from its persistent copy before it is drawn.

    Streamlit deletes the state of widgets that are not drawn in a run, so
    inputs would be lost after visiting another module. Each widget value is
    mirrored to a persistent key (see remember_widget) and restored here.
    Values the widget no longer offers are dropped.
    """
    pkey = persist_key(widget_key, overrides)
    if widget_key in state or pkey not in state:
        return
    value = state[pkey]
    if valid is not None:
        if isinstance(value, list):
            value = [v for v in value if v in valid]
        elif value not in valid:
            return
    state[widget_key] = value


def remember_widget(state: MutableMapping[str, Any], widget_key: str, value: Any,
                    overrides: Mapping[str, str] | None = None) -> None:
    state[persist_key(widget_key, overrides)] = value


def reset_session(state: MutableMapping[str, Any]) -> None:
    """Remove everything: inputs, widget values and results."""
    for key in list(state.keys()):
        del state[key]
