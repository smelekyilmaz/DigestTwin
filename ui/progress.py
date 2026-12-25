"""Which steps have a valid result in this session (sidebar ✓). Reads the session only; computes nothing.

A step counts as done only if its stored result still belongs to the current inputs, using the same checks the
modules use, so a ✓ disappears as soon as a change makes the result stale:
1 digest (fingerprint of the current DNA, topology and enzymes), 2 GA (DNA fingerprint), 3 virtual gel (still
shows the currently valid lanes), 4 real-gel analysis (for the current image), 5 comparison (its expected and
observed inputs are still valid).
"""

from __future__ import annotations

from collections.abc import MutableMapping
from typing import Any

from digesttwin.image.loader import image_hash
from ui.gel_lanes import digest_lane_id
from ui.session import COMPARISON_RESULT, GA_FINGERPRINT, GA_RESULT, REALGEL_RESULT, invalidate_dna_dependents


def _realgel_done(state: MutableMapping[str, Any]) -> bool:
    from ui.tab4 import IMAGE_KEY

    analysis, image = state.get(REALGEL_RESULT), state.get(IMAGE_KEY)
    return analysis is not None and image is not None and analysis.image_sha == image_hash(image["data"])


def done_steps(state: MutableMapping[str, Any]) -> set[int]:
    """Numbers (1–5) of the steps whose result is present and valid."""
    from ui.tab5 import current_gel

    invalidate_dna_dependents(state)  # a GA result for another DNA is removed first (as in app.py)
    done: set[int] = set()
    if digest_lane_id(state) is not None:
        done.add(1)
    if state.get(GA_RESULT) is not None and state.get(GA_FINGERPRINT):
        done.add(2)
    if current_gel(state) is not None:
        done.add(3)
    if _realgel_done(state):
        done.add(4)
    if state.get(COMPARISON_RESULT) is not None and done & {1, 2} and 4 in done:
        done.add(5)
    return done
