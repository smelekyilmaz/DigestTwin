"""K1 (kısmi kesim), second condition (Melek's decision, 2026-12-26): an extra band near the summed length of two
fragments that are neighbours on the map, within the band-matching tolerance. Then K1 comes first and K3 is shown
for the same extra band as a lower-probability explanation. SYNTHETIC hand-built sequences (filler "ACGT", XbaI
sites T^CTAGA starting at the given 1-based positions, so the cut follows that base)."""

from __future__ import annotations

from digesttwin.compare.expert import LEVEL_FULL, LEVEL_LOWER, Context, adjacent_pairs, load_rules, run_rules
from digesttwin.compare.matching import ObservedBand, expected_bands, match_bands
from digesttwin.digest import digest

RULES = load_rules()
SITES = [1000, 2500, 4500]  # cuts after bases 1000, 2500, 4500 of a 7 500 bp DNA


def _seq(n: int = 7500, sites=SITES) -> str:
    s = list(("ACGT" * (n // 4 + 1))[:n])
    for p in sites:
        s[p - 1:p + 5] = list("TCTAGA")
    return "".join(s)


def _run(observed: list[float], circular: bool = False, with_order: bool = True, tol: float = 10.0):
    d = digest(_seq(), ["XbaI"], circular)
    obs = [ObservedBand(bp, i, i) for i, bp in enumerate(observed, start=1)]
    match = match_bands(expected_bands(d.fragment_lengths, 0.02), obs, tol)
    return d, run_rules(RULES, Context(match, None, sequence=_seq(), circular=circular,
                                       digest=d if with_order else None))


def _shown(res) -> list[tuple[str, str]]:
    return [(f.rule.id, f.level) for f in res.explanations]


def test_test_sequence_is_what_the_tests_assume() -> None:
    d = digest(_seq(), ["XbaI"], False)
    assert [c.position for c in d.cut_sites] == SITES and d.fragment_lengths == [1000, 1500, 2000, 3000]
    c = digest(_seq(), ["XbaI"], True)
    assert c.fragment_lengths == [1500, 2000, 4000] and c.fragments[-1].wraps_origin  # last fragment runs over the origin


def test_sum_of_neighbours_k1_first_k3_second() -> None:
    # linear 1000 | 1500 | 2000 | 3000: extra 5 040 bp ≈ 2000 + 3000 (cut after base 4500), above the largest band
    _, res = _run([1000, 1500, 2000, 3000, 5040])
    assert _shown(res) == [("K1", LEVEL_FULL), ("K3", LEVEL_LOWER)]
    k1, k3 = res.explanations
    assert "5 040 bp ≈ 2 000 + 3 000 = 5 000 bp (aradaki kesim: 4500. baz, XbaI)" in k1.evidence
    assert "aradaki kesim bazı moleküllerde olmamış olabilir" in k1.evidence
    assert "aynı fazla bant için K1 daha olası" in k3.note
    assert k3.evidence == "Beklenmeyen bant(lar) 5 040 bp, beklenen en büyük banttan (3 000 bp) büyük"  # K3 text as before


def test_no_sum_only_k3() -> None:
    # 4 000 bp = 1000 + 3000, but those two fragments are not neighbours on a linear map
    _, res = _run([1000, 1500, 2000, 3000, 4000])
    assert _shown(res) == [("K3", LEVEL_FULL)]
    assert res.explanations[0].evidence == "Beklenmeyen bant(lar) 4 000 bp, beklenen en büyük banttan (3 000 bp) büyük"


def test_circular_last_and_first_fragment_are_neighbours_linear_not() -> None:
    lin = digest(_seq(), ["XbaI"], False)
    circ = digest(_seq(), ["XbaI"], True)
    assert adjacent_pairs(lin) == [(0, 1), (1, 2), (2, 3)]
    assert adjacent_pairs(circ) == [(0, 1), (1, 2), (2, 0)]
    # circular 1500 | 2000 | 4000 (4000 runs over the origin): extra 5 600 bp ≈ 4000 + 1500 = last + first fragment
    _, res = _run([1500, 2000, 4000, 5600], circular=True)
    shown = _shown(res)  # K6 (plasmid forms, circular DNA) is a full explanation too; K3 comes after the full ones
    assert shown[0] == ("K1", LEVEL_FULL) and ("K3", LEVEL_LOWER) in shown and ("K3", LEVEL_FULL) not in shown
    assert "4 000 + 1 500 = 5 500 bp (aradaki kesim: 1000. baz, XbaI)" in res.explanations[0].evidence
    # same band on the linear map: 1000 + 3000 (the two ends) are not neighbours, other sums are > 10 % away
    _, res = _run([1000, 1500, 2000, 3000, 5600])
    assert "K1" not in [rid for rid, _ in _shown(res)]


def test_without_fragment_order_old_behaviour() -> None:
    _, res = _run([1000, 1500, 2000, 3000, 5040], with_order=False)
    assert _shown(res) == [("K3", LEVEL_FULL)]
    # the "between" condition works as before, with or without the order
    for order in (True, False):
        _, res = _run([1000, 1500, 2000, 3000, 1750], with_order=order)
        assert _shown(res)[0][0] == "K1"
        assert "beklenen en küçük (1 000 bp) ile en büyük (3 000 bp) bant arasında" in res.explanations[0].evidence


def test_sum_uses_the_band_matching_tolerance() -> None:
    # 5 150 bp is 3 % from 2000 + 3000: within the default 10 %, outside a 2 % matching tolerance
    assert _shown(_run([1000, 1500, 2000, 3000, 5150])[1])[0][0] == "K1"
    assert _shown(_run([1000, 1500, 2000, 3000, 5150], tol=2.0)[1]) == [("K3", LEVEL_FULL)]


def test_k1_limitation_names_scope_and_chance_match() -> None:
    k1 = next(r for r in RULES.active if r.id == "K1")
    assert "üç ve daha fazla parçanın toplamı kapsam dışıdır" in k1.limitation
    assert "tesadüfen de tutabilir" in k1.limitation
    assert k1.precedes == ("K3",)
