"""Ladder calibration: exact fits, no silent pairing, out-of-range flagging."""

from __future__ import annotations

import math

import pytest

from digesttwin.exceptions import CalibrationError
from digesttwin.image.calibration import STATUS_IN, STATUS_OUT, auto_pairs, fit_calibration, validate_pairs

# Fake ladder values (test only): log10(bp) = 4.5 - 0.01*y exactly.
LADDER = [10000, 5000, 2000, 1000, 500, 200]
YS = [(4.5 - math.log10(bp)) / 0.01 for bp in LADDER]


def test_exact_linear_relation() -> None:
    cal = fit_calibration(auto_pairs(YS, LADDER))
    assert cal.r2 == pytest.approx(1.0, abs=1e-12)
    assert cal.loo_max_pct == pytest.approx(0.0, abs=1e-8)
    assert cal.coeffs == pytest.approx((-0.01, 4.5))
    bp, status = cal.predict((4.5 - 3.0) / 0.01)  # 1000 bp position
    assert status == STATUS_IN and bp == pytest.approx(1000)
    assert cal.bp_range == (200, 10000)


def test_out_of_range_gets_no_bp() -> None:
    cal = fit_calibration(auto_pairs(YS, LADDER))
    assert cal.predict(min(YS) - 1) == (None, STATUS_OUT)
    assert cal.predict(max(YS) + 1) == (None, STATUS_OUT)


def test_count_mismatch_is_not_paired_silently() -> None:
    with pytest.raises(CalibrationError, match="elle eşleme"):
        auto_pairs(YS[:-1], LADDER)


def test_manual_mapping() -> None:
    pairs = validate_pairs([(YS[0], 10000), (YS[1], None), (YS[2], 2000), (YS[3], 1000)], LADDER)
    assert pairs == [(YS[0], 10000), (YS[2], 2000), (YS[3], 1000)]
    with pytest.raises(CalibrationError, match="tutarsız"):
        validate_pairs([(YS[0], 1000), (YS[1], 10000)], LADDER)
    with pytest.raises(CalibrationError, match="birden çok"):
        validate_pairs([(YS[0], 1000), (YS[1], 1000)], LADDER)
    with pytest.raises(CalibrationError, match="olmayan"):
        validate_pairs([(YS[0], 1234)], LADDER)


def test_minimum_points_and_quadratic() -> None:
    with pytest.raises(CalibrationError, match="en az 3"):
        fit_calibration(list(zip(YS[:2], LADDER[:2])))
    with pytest.raises(CalibrationError, match="en az 5"):
        fit_calibration(list(zip(YS[:4], LADDER[:4])), degree=2)
    # exact quadratic: log10(bp) = 4.2 - 0.004*y - 0.00002*y^2
    ys = [0.0, 20.0, 50.0, 80.0, 110.0, 140.0]
    pts = [(y, int(round(10 ** (4.2 - 0.004 * y - 0.00002 * y * y)))) for y in ys]
    cal = fit_calibration(pts, degree=2)
    assert cal.r2 > 0.999999 and cal.loo_max_pct < 0.5


def test_non_monotonic_rejected() -> None:
    with pytest.raises(CalibrationError, match="monoton"):
        fit_calibration([(10.0, 100), (20.0, 1000), (30.0, 10000)])
