"""Restriction digest: cut positions and fragment lengths.

Position convention: see digesttwin/models.py. Fragment lengths are measured
between top-strand cut positions.
"""

from __future__ import annotations

from collections.abc import Iterable, Sequence

from Bio.Seq import Seq

from digesttwin.enzymes import resolve_enzyme
from digesttwin.exceptions import DigestTwinError, EnzymeError
from digesttwin.models import CutSite, DigestResult, Fragment

WARN_CIRCULAR_UNCUT = "Kesilmedi: seçilen enzimler halkasal DNA'yı kesmiyor; molekül bütün kalır, parça oluşmaz."
WARN_LINEAR_UNCUT = "Kesim bulunamadı: doğrusal DNA tek parça olarak kalır."


def unique_enzyme_names(names: Iterable[str]) -> tuple[str, ...]:
    """Drop repeated selections, keep first-seen order."""
    return tuple(dict.fromkeys(str(n) for n in names))


def find_cut_sites(seq: str, enzyme_names: Iterable[str], circular: bool) -> list[CutSite]:
    """Return unique cut sites sorted by position.

    Enzymes cutting at the same position share one CutSite (names kept).
    For linear DNA a cut exactly at either end is not a cut and is dropped.
    """
    length = len(seq)
    if length == 0:
        return []
    names = unique_enzyme_names(enzyme_names)
    if not names:
        raise EnzymeError("En az bir enzim seçin.")
    bio_seq = Seq(seq)
    by_position: dict[int, list[str]] = {}
    for name in names:
        enzyme = resolve_enzyme(name)
        for bio_pos in enzyme.search(bio_seq, linear=not circular):
            position = (bio_pos - 1) % length  # bases before the cut, 0..length-1
            if circular:
                position = position or length  # origin junction -> length
            elif not 1 <= bio_pos - 1 <= length - 1:
                continue  # end of a linear molecule: not a cut
            by_position.setdefault(position, [])
            if str(enzyme) not in by_position[position]:
                by_position[position].append(str(enzyme))
    return [CutSite(pos, tuple(by_position[pos])) for pos in sorted(by_position)]


def fragments(length: int, positions: Sequence[int], circular: bool) -> list[Fragment]:
    """Fragments for cut ``positions`` (bases before each cut).

    Linear:   n unique cuts -> n + 1 fragments.
    Circular: n unique cuts -> n fragments; 0 cuts -> no fragments.
    Never returns a 0 bp fragment.
    """
    if length <= 0:
        return []
    if circular:
        cuts = sorted({p % length for p in positions})  # origin junction -> 0
        if not cuts:
            return []
        result: list[Fragment] = []
        for i, cut in enumerate(cuts):
            nxt = cuts[(i + 1) % len(cuts)]
            frag_len = (nxt - cut) % length or length  # single cut -> full length
            start = cut + 1
            end = (cut + frag_len - 1) % length + 1
            result.append(Fragment(start, end, frag_len, wraps_origin=end < start))
        return result
    cuts = sorted({p for p in positions if 0 < p < length})
    bounds = [0, *cuts, length]
    return [Fragment(a + 1, b, b - a) for a, b in zip(bounds, bounds[1:])]


def digest(seq: str, enzyme_names: Iterable[str], circular: bool) -> DigestResult:
    """Full digest with total-length check and warnings."""
    names = unique_enzyme_names(enzyme_names)
    sites = find_cut_sites(seq, names, circular)
    frags = fragments(len(seq), [s.position for s in sites], circular)
    warnings: list[str] = []
    if not sites:
        warnings.append(WARN_CIRCULAR_UNCUT if circular else WARN_LINEAR_UNCUT)
    total_ok: bool | None = None if (circular and not sites) else sum(f.length for f in frags) == len(seq)
    if total_ok is False:
        warnings.append("Parça uzunluklarının toplamı DNA uzunluğuna eşit değil; sonuç güvenilir değil.")
    if any(f.length <= 0 for f in frags):  # guarded by fragments(); must never happen
        raise DigestTwinError("0 bp veya negatif uzunlukta parça oluştu; hesaplama hatası.")
    return DigestResult(
        sequence_length=len(seq),
        circular=circular,
        enzymes=names,
        cut_sites=tuple(sites),
        fragments=tuple(frags),
        total_ok=total_ok,
        warnings=tuple(warnings),
    )
