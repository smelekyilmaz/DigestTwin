"""5th exhibition experiment (human AKR1C3 rs12529, AleI; Shaon et al., 2025, PLoS ONE, DOI 10.1371/journal.pone.0318079,
Fig. 1): sequences, enzyme, ladder and the saved ladder mapping of the gel image.

The C-type sequence is the database sequence (NC_000010.11:5094273-5094722, GRCh38, plus strand); the G-type sequence
differs from it at base 187 only (rs12529 = NC_000010.11:g.5094459). Paper: 450 bp; C allele 261 + 189, G uncut.
"""

from __future__ import annotations

from pathlib import Path

from digesttwin.digest import digest
from digesttwin.enzymes import load_catalog
from digesttwin.gel.ladders import load_ladders
from digesttwin.image.exhibit import load_exhibit_gels
from digesttwin.sequence_io import experiment_sequences, load_registered, load_sequence_registry

REGISTRY = Path(__file__).resolve().parents[1] / "data" / "sequences" / "sequences.yaml"
C_TYPE, G_TYPE = "AKR1C3 AleI, C tipi (kesilir)", "AKR1C3 AleI, G tipi (kesilmez)"
LADDER = "100 bp merdiven, markası yazılmamış (1000-100 arası)"
F, R_RC = "TGCAATTTTCTCCACAGACCA", "TCCTATGGTCACGTACTGCTT"  # R primer AAGCAGTACGTGACCATAGGA, reverse complement


def _seq(name: str) -> str:
    entry = next(e for e in load_sequence_registry(REGISTRY) if e.name == name)
    return load_registered(entry).sequence


def test_akr1c3_sequences_and_alei_digest() -> None:
    c, g = _seq(C_TYPE), _seq(G_TYPE)
    assert len(c) == len(g) == 450
    assert [i + 1 for i, (x, y) in enumerate(zip(c, g)) if x != y] == [187] and (c[186], g[186]) == ("C", "G")
    assert c.startswith(F) and c.endswith(R_RC)  # both primers exact
    cut = digest(c, ["AleI"], False)
    assert len(cut.cut_sites) == 1 and sorted(cut.fragment_lengths, reverse=True) == [261, 189]
    assert sum(cut.fragment_lengths) == 450
    uncut = digest(g, ["AleI"], False)
    assert not uncut.cut_sites and list(uncut.fragment_lengths) == [450]


def test_akr1c3_sequences_are_exhibition_only() -> None:
    offered = {e.name for e in load_sequence_registry(REGISTRY)}
    used = {e.name for e in experiment_sequences(REGISTRY)}
    assert {C_TYPE, G_TYPE} <= offered and not {C_TYPE, G_TYPE} & used


def test_alei_is_selectable_by_hand_but_not_in_the_catalogue() -> None:
    catalog = load_catalog()
    assert len(catalog.names) == 10 and "AleI" not in catalog.names  # the GA catalogue is unchanged
    alei = next(e for e in catalog.manual if e.name == "AleI")
    assert alei.site == "CACNNNNGTG"  # from Bio.Restriction
    assert all(v.startswith("TODO") for _, v in alei.methylation)  # no methylation data invented


def test_unbranded_100bp_ladder_values() -> None:
    ladder = load_ladders().get(LADDER)
    assert ladder is not None and ladder.bands_bp == (1000, 900, 800, 700, 600, 500, 400, 300, 200, 100)
    assert "markayı belirtmiyor" in ladder.source


def test_akr1c3_saved_mapping_has_no_1000_bp_band() -> None:
    gel = next(g for g in load_exhibit_gels().gels if g.name == "akr1c3_ham.png")
    assert gel.ladder == LADDER and gel.ladder_lane == "Şerit 1" and not gel.dark_bands
    assert [bp for _, bp in gel.mapping] == [900, 800, 700, 600, 500, 400, 300, 200, 100]  # 1000 not added
    assert gel.sha256 == ("152932f56f3046fbaeca28b04312d72c5bb148d005cb1add69adb0fdefa84727",)
