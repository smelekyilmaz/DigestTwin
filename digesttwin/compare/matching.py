"""Band-level matching of expected (theoretical) and observed (calibrated) bands.

* Expected fragments are first turned into BANDS with the Stage 3
  co-migration rule (|Δlog10| below the gel.yaml threshold → one band, size =
  geometric mean of its members). Matching is done on bands, not fragments.
* Only observed bands with a calibrated bp take part; bands outside the
  calibration range (or without bp) are listed separately.
* Expected bands outside the calibrated bp range cannot be measured on this
  gel; they are listed separately and are not counted as missing.
* Hungarian algorithm (scipy linear_sum_assignment) on |Δlog10 bp| with an
  explicit "no match" option: the cost matrix is augmented with dummy
  rows/columns of cost log10(1 + tol); pairs outside the % tolerance get a
  prohibitive cost and are never forced.
"""

from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np
from scipy.optimize import linear_sum_assignment

from digesttwin.gel.virtual_gel import group_comigrating

_FORBIDDEN = 1e6


@dataclass(frozen=True)
class ExpectedBand:
    bp: float  # geometric mean of members
    members: tuple[int, ...]  # fragment sizes, largest first

    @property
    def comigrating(self) -> bool:
        return len(self.members) > 1


@dataclass(frozen=True)
class ObservedBand:
    bp: float | None  # None: no calibrated estimate
    y: float
    number: int  # band number in its lane (top = 1)
    intensity: float = 0.0
    status: str = ""


@dataclass(frozen=True)
class MatchPair:
    expected: ExpectedBand
    observed: ObservedBand

    @property
    def error_pct(self) -> float:
        """Signed % error: (observed − expected) / expected × 100."""
        return (self.observed.bp - self.expected.bp) / self.expected.bp * 100.0  # type: ignore[operator]


@dataclass(frozen=True)
class MatchResult:
    pairs: tuple[MatchPair, ...]
    missing: tuple[ExpectedBand, ...]  # comparable expected bands without a partner
    extra: tuple[ObservedBand, ...]  # calibrated observed bands without a partner
    excluded_observed: tuple[ObservedBand, ...]  # not calibrated / outside calibration
    excluded_expected: tuple[ExpectedBand, ...]  # outside the calibrated bp range
    tolerance_pct: float

    @property
    def comparable_expected(self) -> int:
        return len(self.pairs) + len(self.missing)

    @property
    def match_ratio(self) -> float | None:
        return len(self.pairs) / self.comparable_expected if self.comparable_expected else None

    @property
    def mean_abs_error_pct(self) -> float | None:
        return float(np.mean([abs(p.error_pct) for p in self.pairs])) if self.pairs else None


def expected_bands(fragments: Sequence[int], threshold_log10: float) -> list[ExpectedBand]:
    out = []
    for group in group_comigrating([int(f) for f in fragments if f > 0], threshold_log10):
        out.append(ExpectedBand(10 ** float(np.mean([math.log10(m) for m in group])), tuple(group)))
    return out


def within_tolerance(expected_bp: float, observed_bp: float, tolerance_pct: float) -> bool:
    return abs(observed_bp - expected_bp) / expected_bp * 100.0 <= tolerance_pct + 1e-9


def match_bands(expected: Sequence[ExpectedBand], observed: Sequence[ObservedBand], tolerance_pct: float,
                bp_range: tuple[float, float] | None = None) -> MatchResult:
    comparable_obs = [o for o in observed if o.bp is not None]
    excluded_obs = [o for o in observed if o.bp is None]
    if bp_range is not None:
        lo, hi = bp_range
        comparable_exp = [e for e in expected if lo <= e.bp <= hi]
        excluded_exp = [e for e in expected if not lo <= e.bp <= hi]
    else:
        comparable_exp, excluded_exp = list(expected), []
    n, m = len(comparable_exp), len(comparable_obs)
    pairs: list[MatchPair] = []
    if n and m:
        skip = math.log10(1.0 + tolerance_pct / 100.0)  # cost of leaving a band unmatched
        size = n + m
        cost = np.full((size, size), _FORBIDDEN)
        for i, e in enumerate(comparable_exp):
            for j, o in enumerate(comparable_obs):
                if within_tolerance(e.bp, o.bp, tolerance_pct):  # type: ignore[arg-type]
                    cost[i, j] = abs(math.log10(o.bp) - math.log10(e.bp))  # type: ignore[arg-type]
            cost[i, m + i] = skip  # expected i unmatched
        for j in range(m):
            cost[n + j, j] = skip  # observed j unmatched
        cost[n:, m:] = 0.0  # dummy-dummy
        rows, cols = linear_sum_assignment(cost)
        pairs = [MatchPair(comparable_exp[r], comparable_obs[c]) for r, c in zip(rows, cols)
                 if r < n and c < m and cost[r, c] < _FORBIDDEN]
    matched_e = {id(p.expected) for p in pairs}
    matched_o = {id(p.observed) for p in pairs}
    pairs.sort(key=lambda p: -p.expected.bp)
    return MatchResult(
        pairs=tuple(pairs),
        missing=tuple(e for e in comparable_exp if id(e) not in matched_e),
        extra=tuple(o for o in comparable_obs if id(o) not in matched_o),
        excluded_observed=tuple(excluded_obs),
        excluded_expected=tuple(excluded_exp),
        tolerance_pct=tolerance_pct,
    )
