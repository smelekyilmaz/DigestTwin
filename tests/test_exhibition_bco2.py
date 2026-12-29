"""4th exhibition experiment (chicken BCO2, SduI; Wang et al., 2023, Genes 14:671, Fig. 4): sequences, enzyme, ladder.

The G-type sequence is the database sequence (NC_052555.1:6172353-6172795, minus strand); the A-type sequence differs
from it at base 259 only (the paper's c.890A>G = base 890 of XM_417929.6). Expected sizes come from our own digest of
those sequences (paper: 444 bp; G allele 263 + 181).
"""

from __future__ import annotations

from pathlib import Path

from digesttwin.digest import digest
from digesttwin.enzymes import load_catalog
from digesttwin.gel.ladders import load_ladders
from digesttwin.sequence_io import experiment_sequences, load_registered, load_sequence_registry

REGISTRY = Path(__file__).resolve().parents[1] / "data" / "sequences" / "sequences.yaml"
A_TYPE, G_TYPE = "BCO2 SduI, A tipi (kesilmez)", "BCO2 SduI, G tipi (kesilir)"


def _seq(name: str) -> str:
    entry = next(e for e in load_sequence_registry(REGISTRY) if e.name == name)
    return load_registered(entry).sequence


def test_bco2_sequences_and_sduI_digest() -> None:
    a, g = _seq(A_TYPE), _seq(G_TYPE)
    assert len(a) == len(g) == 443
    assert [i + 1 for i, (x, y) in enumerate(zip(a, g)) if x != y] == [259] and (a[258], g[258]) == ("A", "G")
    assert g.startswith("TCCTCTGATTGCTTTACTGAGTTG") and g.endswith("TCTCCAATGATACCTCCTTCCC")  # primer sites
    cut = digest(g, ["SduI"], False)
    assert len(cut.cut_sites) == 1 and sorted(cut.fragment_lengths, reverse=True) == [263, 180]
    uncut = digest(a, ["SduI"], False)
    assert not uncut.cut_sites and list(uncut.fragment_lengths) == [443]


def test_bco2_sequences_are_exhibition_only() -> None:
    offered = {e.name for e in load_sequence_registry(REGISTRY)}
    used = {e.name for e in experiment_sequences(REGISTRY)}
    assert {A_TYPE, G_TYPE} <= offered and not {A_TYPE, G_TYPE} & used


def test_sduI_is_selectable_by_hand_but_not_in_the_catalogue() -> None:
    catalog = load_catalog()
    assert len(catalog.names) == 10 and "SduI" not in catalog.names  # the GA catalogue is unchanged
    sdui = next(e for e in catalog.manual if e.name == "SduI")
    assert sdui.site == "GDGCHC"  # from Bio.Restriction
    assert all(v.startswith("TODO") for _, v in sdui.methylation)  # no methylation data invented


def test_takara_dl2000_ladder_values() -> None:
    ladder = load_ladders().get("Takara DL2000 (2000-100 arası)")
    assert ladder is not None and ladder.bands_bp == (2000, 1000, 750, 500, 250, 100)
    assert "3427A_DS.v1901Da.pdf" in ladder.source and "doğrulanmadı" not in ladder.source
