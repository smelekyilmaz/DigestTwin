"""Methylation motifs at restriction sites (Dam: GATC, Dcm: CC(A/T)GG).

Sensitivity of each catalogue enzyme (dam / dcm / cpg) comes from
config/enzymes.yaml (NEB table, entered by the DigestTwin team); nothing is written in code.
This module only computes, from the sequence, whether a Dam or Dcm motif
overlaps (shares at least one base with) the recognition site behind a cut.

Site location: Bio.Restriction ``search()`` returns site_start + fst5
(1-based), and DigestTwin's cut position is search() − 1, so the 1-based
site start is ``position + 1 − fst5`` (checked in tests/test_methylation.py).
"""

from __future__ import annotations

import re
from collections.abc import Mapping

from digesttwin.enzymes import resolve_enzyme

DAM = "dam"
DCM = "dcm"
CPG = "cpg"
KINDS = (DAM, DCM, CPG)
MOTIFS = {DAM: re.compile(r"(?=(GATC))"), DCM: re.compile(r"(?=(CC[AT]GG))")}
MOTIF_TEXT = {DAM: "GATC (Dam)", DCM: "CC(A/T)GG (Dcm)"}
NOT_SENSITIVE = "duyarlı değil"
PARTIAL_MARK = "(scol)"  # NEB: blocked by some overlapping combinations -> partial / uncertain
CLASS_SENSITIVE = "duyarlı"
CLASS_PARTIAL = "kısmi/belirsiz"
CLASS_NOT = "duyarlı değil"


def sensitivity_class(methylation: Mapping[str, str] | None, kind: str) -> str | None:
    """CLASS_SENSITIVE / CLASS_PARTIAL / CLASS_NOT from the catalogue text; None when missing or TODO (unknown)."""
    value = (methylation or {}).get(kind)
    if value is None or not str(value).strip() or str(value).strip().upper().startswith("TODO"):
        return None
    text = str(value).strip()
    if text == NOT_SENSITIVE:
        return CLASS_NOT
    return CLASS_PARTIAL if PARTIAL_MARK in text else CLASS_SENSITIVE


def is_sensitive(methylation: Mapping[str, str] | None, kind: str) -> bool | None:
    """True (sensitive or partial) / False; None when the value is missing or TODO (unknown)."""
    cls = sensitivity_class(methylation, kind)
    return None if cls is None else cls != CLASS_NOT


def site_start(enzyme: str, cut_position: int, length: int, circular: bool) -> int:
    """1-based start of the recognition site whose top-strand cut is after ``cut_position``."""
    enz = resolve_enzyme(enzyme)
    start = cut_position + 1 - int(enz.fst5)
    return (start - 1) % length + 1 if circular else start


def overlapping_motifs(sequence: str, circular: bool, start: int, size: int, kind: str) -> list[int]:
    """1-based starts of Dam/Dcm motifs that share at least one base with the site [start, start + size − 1]."""
    pattern = MOTIFS[kind]
    n = len(sequence)
    m = 5 if kind == DCM else 4
    site = {(start - 1 + k) % n if circular else start - 1 + k for k in range(size)}
    lo = start - 1 - (m - 1)
    window = range(lo, start - 1 + size + m - 1)
    if circular:
        text = "".join(sequence[i % n] for i in window)
        offset = lo
    else:
        a, b = max(0, lo), min(n, window.stop)
        text, offset = sequence[a:b], a
    hits = []
    for match in pattern.finditer(text):
        first = offset + match.start()
        motif = {(first + k) % n if circular else first + k for k in range(m)}
        if motif & site:
            hits.append((first % n if circular else first) + 1)
    return sorted(set(hits))
