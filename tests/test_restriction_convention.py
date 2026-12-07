"""Pin down the Bio.Restriction search() position convention on hand-checkable DNA.

Convention (verified below, Biopython 1.88):
    search() returns, for each site, the 1-based index of the FIRST base AFTER
    the top-strand cut. Example: EcoRI = G^AATTC. In AAGAATTCAA the site starts
    at base 3 (G), the cut is between base 3 and base 4, and search() returns 4.

DigestTwin stores ``position = search() - 1`` = number of bases before the cut
(see digesttwin/models.py). For circular DNA search() also finds sites that run
across the origin; a cut exactly on the origin junction is reported as 1.
For linear DNA a cut exactly at either end is not reported.
"""

from __future__ import annotations

from Bio.Restriction import Acc65I, EcoRI, KpnI, MboI, NlaIII
from Bio.Seq import Seq

from digesttwin.digest import digest, find_cut_sites
from tests.conftest import assert_digest_invariants


def test_linear_search_returns_first_base_after_cut() -> None:
    # A A G | A A T T C A A   (1-based: G=3, cut between 3 and 4)
    seq = Seq("AAGAATTCAA")
    assert EcoRI.search(seq, linear=True) == [4]
    assert [str(f) for f in EcoRI.catalyse(seq, linear=True)] == ["AAG", "AATTCAA"]
    # DigestTwin position = bases before the cut = 3
    assert [s.position for s in find_cut_sites("AAGAATTCAA", ["EcoRI"], circular=False)] == [3]


def test_xbai_example_position_is_search_minus_one() -> None:
    # aaTCTAGAaaaa -> AATCTAGAAAAA (12 bp). XbaI T^CTAGA, site at bases 3-8.
    # Cut between base 3 and base 4: DigestTwin i = 3, Bio.Restriction search() = i + 1 = 4.
    from Bio.Restriction import XbaI

    assert XbaI.search(Seq("AATCTAGAAAAA"), linear=True) == [4]
    result = digest("AATCTAGAAAAA", ["XbaI"], circular=False)
    assert [s.position for s in result.cut_sites] == [3]
    assert result.fragment_lengths == [3, 9]
    assert_digest_invariants(result)


def test_circular_search_finds_site_across_origin() -> None:
    # ATTCAAAAGA: GA (bases 9-10) + ATTC (bases 1-4) = GAATTC only when circular.
    # Cut after G at base 9 -> search() returns 10; linear search finds nothing.
    seq = Seq("ATTCAAAAGA")
    assert EcoRI.search(seq, linear=False) == [10]
    assert EcoRI.search(seq, linear=True) == []


def test_cut_on_origin_junction_reported_as_one() -> None:
    # AATTCAAAAG circular: G(10) + AATTC(1-5); cut between base 10 and base 1.
    assert EcoRI.search(Seq("AATTCAAAAG"), linear=False) == [1]
    # MboI ^GATC at the very start: circular -> junction cut, linear -> no cut.
    assert MboI.search(Seq("GATCAAAA"), linear=False) == [1]
    assert MboI.search(Seq("GATCAAAA"), linear=True) == []
    # NlaIII CATG^ at the very end of linear DNA: cut would be at the end -> not reported.
    assert NlaIII.search(Seq("AAAACATG"), linear=True) == []


def test_isoschizomers_with_different_cut_positions_are_separate_cuts() -> None:
    # Acc65I G^GTACC and KpnI GGTAC^C share the site GGTACC (bases 3-8 of AAGGTACCAA)
    # but cut at different places: after base 3 vs after base 7 -> two cuts.
    seq = Seq("AAGGTACCAA")
    assert Acc65I.search(seq) == [4]
    assert KpnI.search(seq) == [8]
    result = digest("AAGGTACCAA", ["Acc65I", "KpnI"], circular=False)
    assert [s.position for s in result.cut_sites] == [3, 7]
    assert result.fragment_lengths == [3, 4, 3]
    assert_digest_invariants(result)
