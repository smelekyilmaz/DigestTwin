"""Ladder calibration: log10(bp) as a polynomial of the band position y (px).

* Ladder bands are paired with known sizes top-down (largest bp at the
  smallest y) only when the counts agree. Otherwise a CalibrationError asks
  for a manual mapping; nothing is paired silently.
* Linear fit by default (>= 3 points, so leave-one-out is defined); quadratic
  is optional with >= 5 points. The fit must be monotonic (bp falls as y grows)
  over the calibrated range.
* Reported: R², leave-one-out % bp error (mean, max), calibrated range.
* A band outside the calibrated y range gets no bp ("kalibrasyon dışı").
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np

from digesttwin.exceptions import CalibrationError

STATUS_IN = "kalibrasyon içinde"
STATUS_OUT = "kalibrasyon dışı"
STATUS_NONE = "kalibrasyon yok"
STATUS_LADDER = "merdiven bandı"


@dataclass(frozen=True)
class Calibration:
    degree: int
    coeffs: tuple[float, ...]  # numpy.polyfit order (highest power first): log10(bp) = poly(y)
    points: tuple[tuple[float, int], ...]  # (y, bp)
    r2: float
    loo_errors_pct: tuple[float, ...]
    y_range: tuple[float, float]
    bp_range: tuple[int, int]
    ladder_name: str = ""

    @property
    def loo_mean_pct(self) -> float:
        return float(np.mean(self.loo_errors_pct))

    @property
    def loo_max_pct(self) -> float:
        return float(np.max(self.loo_errors_pct))

    def bp_at(self, y: float) -> float:
        """Model value at y (also outside the range; callers use predict())."""
        return float(10 ** np.polyval(self.coeffs, y))

    def predict(self, y: float) -> tuple[float | None, str]:
        lo, hi = self.y_range
        if lo <= y <= hi:
            return self.bp_at(y), STATUS_IN
        return None, STATUS_OUT


def auto_pairs(ladder_ys: Sequence[float], ladder_bp: Sequence[int]) -> list[tuple[float, int]]:
    """Pair detected ladder bands with known sizes top-down; refuse when counts differ."""
    if len(ladder_ys) != len(ladder_bp):
        raise CalibrationError(
            f"Merdiven şeridinde {len(ladder_ys)} bant bulundu, merdivende {len(ladder_bp)} bant var. "
            "Otomatik eşleme yapılmadı; elle eşleme tablosunu doldurun.")
    return list(zip(sorted(ladder_ys), sorted(ladder_bp, reverse=True)))


def validate_pairs(pairs: Sequence[tuple[float, int | None]], ladder_bp: Sequence[int]) -> list[tuple[float, int]]:
    """Check a manual mapping: known sizes, no repeats, larger bp higher up (smaller y)."""
    used = [(float(y), int(bp)) for y, bp in pairs if bp is not None]
    allowed = set(int(b) for b in ladder_bp)
    if any(bp not in allowed for _, bp in used):
        raise CalibrationError("Eşlemede merdivende olmayan bir bp değeri var.")
    if len({bp for _, bp in used}) != len(used):
        raise CalibrationError("Aynı bp değeri birden çok banda eşlendi.")
    ordered = sorted(used)
    if any(a[1] <= b[1] for a, b in zip(ordered, ordered[1:])):
        raise CalibrationError("Eşleme sırası tutarsız: üstteki (küçük y) bant daha büyük bp olmalı.")
    return ordered


def _fit(ys: np.ndarray, logs: np.ndarray, degree: int) -> np.ndarray:
    return np.polyfit(ys, logs, degree)


def fit_calibration(points: Sequence[tuple[float, int]], degree: int = 1, min_linear: int = 3,
                    min_quadratic: int = 5, ladder_name: str = "") -> Calibration:
    if degree not in (1, 2):
        raise CalibrationError("Kalibrasyon derecesi 1 veya 2 olmalı.")
    need = min_linear if degree == 1 else min_quadratic
    if len(points) < need:
        raise CalibrationError(f"{'Doğrusal' if degree == 1 else '2. derece'} kalibrasyon için en az {need} "
                               f"eşlenmiş merdiven bandı gerekir (şu an {len(points)}).")
    ys = np.array([p[0] for p in points], dtype=float)
    bps = np.array([p[1] for p in points], dtype=float)
    if len(set(ys.round(6))) != len(ys):
        raise CalibrationError("İki merdiven bandı aynı konumda.")
    logs = np.log10(bps)
    coeffs = _fit(ys, logs, degree)
    grid = np.linspace(ys.min(), ys.max(), 200)
    if np.any(np.diff(np.polyval(coeffs, grid)) >= 0):
        raise CalibrationError("Kalibrasyon eğrisi monoton değil (y arttıkça bp azalmalı). Eşlemeyi veya dereceyi kontrol edin.")
    fitted = np.polyval(coeffs, ys)
    ss_res = float(np.sum((logs - fitted) ** 2))
    ss_tot = float(np.sum((logs - logs.mean()) ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 0.0
    loo = []
    for i in range(len(ys)):
        keep = np.arange(len(ys)) != i
        c = _fit(ys[keep], logs[keep], degree)
        loo.append(abs(10 ** np.polyval(c, ys[i]) - bps[i]) / bps[i] * 100.0)
    return Calibration(degree, tuple(float(c) for c in coeffs), tuple((float(y), int(b)) for y, b in zip(ys, bps)),
                       r2, tuple(float(e) for e in loo), (float(ys.min()), float(ys.max())),
                       (int(bps.min()), int(bps.max())), ladder_name)
