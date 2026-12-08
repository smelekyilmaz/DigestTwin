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


# --- local interpolation (point to point) -------------------------------------------------------------------
from digesttwin.image.calibration import METHOD_LINEAR, METHOD_LOCAL, METHOD_QUADRATIC, fit_local, fit_method  # noqa: E402


def test_local_interpolation_hand_computed() -> None:
    # two neighbouring ladder bands: y=100 -> 1000 bp, y=200 -> 100 bp; midway (y=150) log10 is 2.5 -> 316.23 bp
    cal = fit_local([(100.0, 1000), (200.0, 100), (300.0, 50)])
    bp, status = cal.predict(150.0)
    assert status == STATUS_IN and bp == pytest.approx(10 ** 2.5)
    # 3/4 of the way from 100 bp (y=200) to 50 bp (y=300): log10 = 2 - 0.75*log10(2)
    assert cal.predict(275.0)[0] == pytest.approx(10 ** (2 - 0.75 * math.log10(2)))
    assert cal.predict(200.0)[0] == pytest.approx(100)  # exact at a ladder band
    assert cal.r2 is None and "tanımsız" in cal.r2_text and cal.method == METHOD_LOCAL


def test_local_interpolation_uses_only_the_two_enclosing_bands() -> None:
    # a far-away outlier ladder point changes a global fit but not the local estimate between other neighbours
    base = [(100.0, 1000), (200.0, 100), (300.0, 50), (400.0, 40)]
    moved = [(100.0, 1000), (200.0, 100), (300.0, 50), (400.0, 10)]
    assert fit_local(base).predict(150.0)[0] == pytest.approx(fit_local(moved).predict(150.0)[0])
    assert fit_calibration(base).predict(150.0)[0] != pytest.approx(fit_calibration(moved).predict(150.0)[0])


def test_local_interpolation_no_extrapolation_and_loo() -> None:
    cal = fit_local(auto_pairs(YS, LADDER))
    assert cal.predict(min(YS) - 1) == (None, STATUS_OUT) and cal.predict(max(YS) + 1) == (None, STATUS_OUT)
    # exact log-linear ladder: interior LOO errors are 0; endpoints have no enclosing pair, so 4 LOO values for 6 bands
    assert len(cal.loo_errors_pct) == len(LADDER) - 2 and cal.loo_max_pct == pytest.approx(0.0, abs=1e-8)


def test_local_interpolation_refuses_bad_input() -> None:
    with pytest.raises(CalibrationError, match="en az 3"):
        fit_local([(10.0, 1000), (20.0, 100)])
    with pytest.raises(CalibrationError, match="monoton"):
        fit_local([(10.0, 1000), (20.0, 2000), (30.0, 100)])


def test_fit_method_dispatch() -> None:
    pts = auto_pairs(YS, LADDER)
    assert [fit_method(pts, m).method for m in (METHOD_LOCAL, METHOD_LINEAR, METHOD_QUADRATIC)] == \
        [METHOD_LOCAL, METHOD_LINEAR, METHOD_QUADRATIC]
    with pytest.raises(CalibrationError, match="Bilinmeyen"):
        fit_method(pts, "spline")


# --- local reciprocal relation (Southern) ----------------------------------------------------------------------

from digesttwin.image.calibration import (  # noqa: E402
    METHOD_SOUTHERN,
    SOUTHERN_NOTE,
    STATUS_FAIL,
    fit_southern,
    fit_southern_window,
    southern_window,
)

S_L0, S_C, S_Y0 = 40.0, 90000.0, 20.0  # synthetic Southern parameters: (L - L0)(y - y0) = c
S_BP = [10000, 5000, 3000, 2000, 1500, 1000, 700, 500, 300, 200, 100]


def _southern_y(bp: float) -> float:
    return S_Y0 + S_C / (bp - S_L0)


def _southern_ladder() -> list[tuple[float, int]]:
    return [(_southern_y(bp), bp) for bp in S_BP]


def test_southern_exact_on_data_from_the_southern_relation() -> None:
    cal = fit_method(_southern_ladder(), METHOD_SOUTHERN)
    assert cal.method == METHOD_SOUTHERN and cal.r2 is None and "tanımsız" in cal.r2_text
    assert cal.loo_max_pct == pytest.approx(0.0, abs=1e-8) and cal.loo_failed == 0
    for bp in (9000, 4000, 1200, 800, 250, 150, 110):  # interior (4 points) and edge windows (3 points)
        est, status = cal.predict(_southern_y(bp))
        assert status == STATUS_IN and est == pytest.approx(bp, rel=1e-9)
    assert "Elder ve Southern 1983" in SOUTHERN_NOTE and "(L − L0)(m − m0) = c" in SOUTHERN_NOTE


def test_southern_window_uses_two_neighbours_per_side_or_three_at_an_edge() -> None:
    ys = [p[0] for p in _southern_ladder()]
    assert southern_window(ys, _southern_y(1200)) == [3, 4, 5, 6]  # between 1500 (4) and 1000 (5)
    assert southern_window(ys, _southern_y(8000)) == [0, 1, 2]  # top edge
    assert southern_window(ys, _southern_y(150)) == [8, 9, 10]  # bottom edge


def test_southern_uses_only_the_neighbouring_ladder_bands() -> None:
    base = _southern_ladder()
    y = _southern_y(1200)  # window = bands 3..6
    moved = list(base)
    moved[0] = (base[0][0] + 5.0, base[0][1])  # far band moves: prediction unchanged
    moved[10] = (base[10][0] - 5.0, base[10][1])
    assert fit_southern(moved).predict(y)[0] == pytest.approx(fit_southern(base).predict(y)[0], rel=1e-12)
    near = list(base)
    near[6] = (base[6][0] + 3.0, base[6][1])  # a window band moves: prediction changes
    assert fit_southern(near).predict(y)[0] != pytest.approx(fit_southern(base).predict(y)[0], rel=1e-6)


def test_southern_no_estimate_outside_the_ladder_range() -> None:
    cal = fit_southern(_southern_ladder())
    ys = [p[0] for p in _southern_ladder()]
    assert cal.predict(min(ys) - 1) == (None, STATUS_OUT) and cal.predict(max(ys) + 1) == (None, STATUS_OUT)


def test_southern_unstable_fit_gives_no_estimate_with_reason() -> None:
    assert fit_southern_window([(0.0, 1000), (1.0, 900), (2.0, 800)], 1.5) == (None, "tekil denklem sistemi")  # collinear
    concave = fit_southern_window([(0.0, 1000), (1.0, 980), (2.0, 940), (3.0, 860)], 1.5)
    assert concave[0] is None and concave[1]
    pts = _southern_ladder()
    pts[5] = (pts[5][0], 1450)  # 1000 -> 1450 bp: the curve bends the wrong way around band 5
    cal = fit_southern(pts)
    bp, status = cal.predict((pts[4][0] + pts[5][0]) / 2)
    assert bp is None and status.startswith(STATUS_FAIL) and "c ≤ 0" in status
    assert cal.predict((pts[1][0] + pts[2][0]) / 2)[1] == STATUS_IN  # other windows still predict
    assert math.isnan(cal.bp_at((pts[4][0] + pts[5][0]) / 2))  # curve plot leaves a gap


def test_southern_needs_four_bands_and_a_stable_leave_one_out() -> None:
    with pytest.raises(CalibrationError, match="en az 4"):
        fit_southern(_southern_ladder()[:3])
    with pytest.raises(CalibrationError, match="hiçbir bantta"):
        fit_southern([(0.0, 1000), (1.0, 980), (2.0, 940), (3.0, 860), (4.0, 700)])  # concave everywhere
