"""Shared test helpers."""

from __future__ import annotations

from digesttwin.models import DigestResult


def assert_digest_invariants(result: DigestResult) -> None:
    """Rules every digest must satisfy (CLAUDE.md, scientific rules).

    - no fragment of 0 bp (or negative)
    - sum of fragments == DNA length whenever fragments exist
    - linear: n unique cuts -> n + 1 fragments; circular: n -> n
    - circular with 0 cuts -> no fragments, total check not applicable (None)
    - cut positions unique, sorted and inside the allowed range
    """
    length = result.sequence_length
    lengths = result.fragment_lengths
    n = len(result.cut_sites)
    assert all(x > 0 for x in lengths), f"0 bp veya negatif parça: {lengths}"
    positions = [s.position for s in result.cut_sites]
    assert positions == sorted(set(positions)), f"kesimler benzersiz/sıralı değil: {positions}"
    if result.circular:
        assert all(1 <= p <= length for p in positions), positions
        assert len(lengths) == n
        if n == 0:
            assert result.total_ok is None
            assert any("Kesilmedi" in w for w in result.warnings)
            return
    else:
        assert all(1 <= p <= length - 1 for p in positions), positions
        assert len(lengths) == n + 1
    assert sum(lengths) == length, f"toplam {sum(lengths)} != {length}"
    assert result.total_ok is True
    for site in result.cut_sites:
        assert site.enzymes and len(site.enzymes) == len(set(site.enzymes))
