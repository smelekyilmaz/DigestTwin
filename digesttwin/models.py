"""Data classes shared by the computation modules.

Position convention used everywhere in DigestTwin
-------------------------------------------------
A cut is described by ``position`` = i = the last base before the cut on the
top strand (1-based), i.e. the cut is between base i and base i + 1.
UI column name: "Kesimden önceki son baz (1 tabanlı)". See docs/ARCHITECTURE.md.

* Linear DNA:   1 <= position <= length - 1 (a cut at either end is no cut).
* Circular DNA: 1 <= position <= length; ``position == length`` means the cut
  lies exactly on the origin junction (between the last and the first base).

Bio.Restriction ``search()`` returns ``position + 1`` (the first base after the
cut); see tests/test_restriction_convention.py.
"""

from __future__ import annotations

from dataclasses import dataclass, field

# Source labels (shown in the UI). "gerçek" is intentionally not used yet.
LABEL_USER = "kullanıcı girdisi"
LABEL_REFERENCE = "referans"
LABEL_SYNTHETIC = "sentetik"
SOURCE_LABELS: frozenset[str] = frozenset({LABEL_USER, LABEL_REFERENCE, LABEL_SYNTHETIC})

# DNA source (origin of the DNA; Module 01). Used by the expert rules (methylation explanations).
DNA_SOURCE_BACTERIAL = "bakteri"
DNA_SOURCE_EUKARYOTIC = "okaryotik"
DNA_SOURCE_UNKNOWN = "bilinmiyor"
DNA_SOURCE_UNKNOWN_SYNTHETIC = "bilinmiyor_sentetik"  # demo data
DNA_SOURCE_LABELS = {DNA_SOURCE_UNKNOWN: "bilinmiyor", DNA_SOURCE_BACTERIAL: "bakteri / plazmit / faj",
                     DNA_SOURCE_EUKARYOTIC: "ökaryotik", DNA_SOURCE_UNKNOWN_SYNTHETIC: "bilinmiyor (sentetik)"}


def dna_source_class(source: str | None) -> str:
    """bakteri | okaryotik | bilinmiyor (the synthetic demo counts as unknown)."""
    return source if source in (DNA_SOURCE_BACTERIAL, DNA_SOURCE_EUKARYOTIC) else DNA_SOURCE_UNKNOWN


# End types (UI text).
END_BLUNT = "küt"
END_5_OVERHANG = "5' çıkıntı"
END_3_OVERHANG = "3' çıkıntı"


@dataclass(frozen=True)
class SequenceRecord:
    """A validated, upper-case DNA sequence (A/C/G/T only) with its origin."""

    name: str
    sequence: str
    source_label: str

    def __post_init__(self) -> None:
        if self.source_label not in SOURCE_LABELS:
            raise ValueError(f"Geçersiz kaynak etiketi: {self.source_label!r}")

    def __len__(self) -> int:
        return len(self.sequence)


@dataclass(frozen=True)
class EnzymeInfo:
    """Catalogue enzyme; every field except ``source`` is read from Bio.Restriction."""

    name: str
    site: str
    cut_notation: str  # Bio.Restriction elucidate(): ^ top-strand cut, _ bottom-strand cut
    end_type: str
    source: str = ""
    methylation: tuple[tuple[str, str], ...] = ()  # (dam | dcm | cpg, sensitivity text) from config/enzymes.yaml

    @property
    def methylation_map(self) -> dict[str, str]:
        return dict(self.methylation)


@dataclass(frozen=True)
class CutSite:
    """One unique cut position and every selected enzyme that cuts there."""

    position: int
    enzymes: tuple[str, ...]


@dataclass(frozen=True)
class Fragment:
    """A fragment between two cuts. ``start``/``end`` are 1-based, inclusive.

    For circular DNA a fragment may run across the origin; then ``end < start``
    and ``wraps_origin`` is True.
    """

    start: int
    end: int
    length: int
    wraps_origin: bool = False


@dataclass(frozen=True)
class DigestResult:
    """Outcome of a digest.

    ``total_ok`` is True/False when fragments exist (sum of lengths == DNA
    length), and None for an uncut circular molecule (no fragments produced).
    """

    sequence_length: int
    circular: bool
    enzymes: tuple[str, ...]
    cut_sites: tuple[CutSite, ...]
    fragments: tuple[Fragment, ...]
    total_ok: bool | None
    warnings: tuple[str, ...] = field(default_factory=tuple)

    @property
    def fragment_lengths(self) -> list[int]:
        return [f.length for f in self.fragments]
