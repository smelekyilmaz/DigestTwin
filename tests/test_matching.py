"""Band matching: Hungarian with a 'no match' option, tolerance, co-migration, exclusions."""

from __future__ import annotations

import pytest

from digesttwin.compare.matching import ExpectedBand, ObservedBand, expected_bands, match_bands

T = 0.02  # Stage 3 co-migration threshold (gel.yaml)


def _obs(*bps: float | None) -> list[ObservedBand]:
    return [ObservedBand(bp, 10.0 * i, i) for i, bp in enumerate(bps, start=1)]


def _exp(*bps: int) -> list[ExpectedBand]:
    return expected_bands(bps, T)


def test_perfect_match() -> None:
    m = match_bands(_exp(3000, 1500, 800), _obs(3010, 1495, 801), 10)
    assert len(m.pairs) == 3 and not m.missing and not m.extra
    assert m.match_ratio == 1.0 and m.mean_abs_error_pct == pytest.approx((10 / 3000 + 5 / 1500 + 1 / 800) / 3 * 100)
    assert [round(p.expected.bp) for p in m.pairs] == [3000, 1500, 800]


def test_missing_and_extra() -> None:
    m = match_bands(_exp(3000, 1500, 800), _obs(3000, 1500, 400), 10)
    assert [round(e.bp) for e in m.missing] == [800]
    assert [o.bp for o in m.extra] == [400]
    assert m.match_ratio == pytest.approx(2 / 3)


def test_out_of_tolerance_is_never_forced() -> None:
    m = match_bands(_exp(1000), _obs(1150), 10)  # +15 %
    assert m.pairs == () and len(m.missing) == 1 and len(m.extra) == 1
    m = match_bands(_exp(1000), _obs(900), 10)  # exactly -10 %: allowed
    assert len(m.pairs) == 1 and m.pairs[0].error_pct == pytest.approx(-10)


def test_optimal_not_greedy() -> None:
    # greedy (closest first) would pair 1000<->1040 and leave 1090 unmatched against 1150 (out of tol)
    m = match_bands(_exp(1000, 1150), _obs(1040, 1090), 10)
    assert len(m.pairs) == 2


def test_comigrating_expected_fragments_form_one_band() -> None:
    bands = _exp(3000, 1040, 1000)
    assert [b.members for b in bands] == [(3000,), (1040, 1000)]
    assert bands[1].bp == pytest.approx((1040 * 1000) ** 0.5)  # geometric mean
    m = match_bands(bands, _obs(3000, 1020), 10)
    assert len(m.pairs) == 2 and not m.missing  # the pair is ONE expected band, not a missing fragment


def test_uncalibrated_and_out_of_range_are_excluded() -> None:
    m = match_bands(_exp(20000, 1000, 50), _obs(1000, None), 10, bp_range=(100, 10000))
    assert len(m.pairs) == 1 and not m.missing and not m.extra
    assert sorted(round(e.bp) for e in m.excluded_expected) == [50, 20000]
    assert len(m.excluded_observed) == 1


def test_empty_inputs() -> None:
    m = match_bands([], _obs(1000), 10)
    assert m.pairs == () and m.match_ratio is None and len(m.extra) == 1
    m = match_bands(_exp(1000), [], 10)
    assert m.match_ratio == 0.0 and m.mean_abs_error_pct is None
