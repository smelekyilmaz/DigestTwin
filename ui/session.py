"""Central session state and invalidation of stale results.

Every stored result keeps a fingerprint of the inputs it was computed from.
When the current inputs (DNA, topology, enzyme selection) produce a different
fingerprint, the result and everything that depends on it are deleted, so an
outdated result is never shown as if it were valid.

Functions take any MutableMapping (st.session_state in the app, a dict in
tests), so this module does not need Streamlit to be tested.
"""

from __future__ import annotations

import hashlib
from collections.abc import Iterable, MutableMapping
from typing import Any

from digesttwin.models import DigestResult

# Module 01 inputs shared with other modules (not widget keys, so they survive
# navigation). Written by ui/tab1.py on every run.
DNA_RECORD = "dna_record"  # SequenceRecord | None (None = no valid DNA)
DNA_CIRCULAR = "dna_circular"  # bool
TAB1_ENZYMES = "tab1_enzymes"  # list[str]; Module 02 "apply" writes here

DIGEST_RESULT = "digest_result"
DIGEST_FINGERPRINT = "digest_fingerprint"

# Keys that become invalid when the digest inputs change. Later stages
# (virtual gel, comparison) add their result keys here.
DIGEST_DEPENDENT_KEYS: tuple[str, ...] = (DIGEST_RESULT, DIGEST_FINGERPRINT)


def digest_fingerprint(sequence: str | None, circular: bool, enzymes: Iterable[str]) -> str | None:
    """Fingerprint of the digest inputs; None when there is no valid input."""
    names = sorted(set(enzymes))
    if not sequence or not names:
        return None
    payload = f"{sequence}|{'circular' if circular else 'linear'}|{','.join(names)}"
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()


def invalidate_if_changed(state: MutableMapping[str, Any], current: str | None) -> bool:
    """Delete digest results whose inputs differ from ``current``.

    Returns True if something was invalidated.
    """
    stored = state.get(DIGEST_FINGERPRINT)
    if DIGEST_RESULT in state and (current is None or stored != current):
        for key in DIGEST_DEPENDENT_KEYS:
            state.pop(key, None)
        return True
    return False


def store_digest(state: MutableMapping[str, Any], result: DigestResult, fingerprint: str) -> None:
    state[DIGEST_RESULT] = result
    state[DIGEST_FINGERPRINT] = fingerprint


def current_digest(state: MutableMapping[str, Any], current: str | None) -> DigestResult | None:
    """Return the stored result only if it belongs to the current inputs."""
    if current is not None and state.get(DIGEST_FINGERPRINT) == current:
        return state.get(DIGEST_RESULT)
    return None


def reset_session(state: MutableMapping[str, Any]) -> None:
    """Remove everything: inputs, widget values and results."""
    for key in list(state.keys()):
        del state[key]
