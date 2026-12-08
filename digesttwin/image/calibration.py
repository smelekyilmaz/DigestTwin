"""Ladder calibration: log10(bp) as a function of the band position y (px).

Three methods:
* ``local`` (default in the app): local interpolation, point to point. The bp
  of a band is found by linear interpolation of log10(bp) against y between the
  two ladder bands that enclose it. Exact at the ladder bands, so R² is not
  defined; leave-one-out uses the interior ladder bands only.
* ``linear`` / ``quadratic``: one global polynomial of degree 1 or 2.

* Ladder bands are paired with known sizes top-down (largest bp at the
  smallest y) only when the counts agree. Otherwise a CalibrationError asks
  for a manual mapping; nothing is paired silently.
* Polynomial fits need >= 3 (linear) or >= 5 (quadratic) points; local
  interpolation needs >= 3 (one interior point for leave-one-out). Every
  method must be monotonic (bp falls as y grows) over the calibrated range.
* Reported: R² (polynomials only), leave-one-out % bp error (mean, max),
  calibrated range.
* A band outside the calibrated y range gets no bp ("kalibrasyon dışı") with
  every method: there is no extrapolation.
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

METHOD_LOCAL = "local"
METHOD_LINEAR = "linear"
METHOD_QUADRATIC = "quadratic"
METHOD_LABELS = {METHOD_LOCAL: "yerel interpolasyon (noktadan noktaya)", METHOD_LINEAR: "doğrusal",
                 METHOD_QUADRATIC: "2. derece"}
METHODS = tuple(METHOD_LABELS)


@dataclass(frozen=True)
class Calibration:
    degree: int  # polynomial degree; 0 for local interpolation
    coeffs: tuple[float, ...]  # numpy.polyfit order (highest power first): log10(bp) = poly(y); empty for local
    points: tuple[tuple[float, int], ...]  # (y, bp), sorted by y
    r2: float | None  # None for local interpolation (exact at the ladder bands)
    loo_errors_pct: tuple[float, ...]
    y_range: tuple[float, float]
    bp_range: tuple[int, int]
    ladder_name: str = ""
    method: str = METHOD_LINEAR

    @property
    def label(self) -> str:
        return METHOD_LABELS[self.method]

    @property
    def r2_text(self) -> str:
        return "R²: tanımsız (interpolasyon merdiven noktalarından geçer)" if self.r2 is None else f"R² = {self.r2:.4f}"

    @property
    def loo_mean_pct(self) -> float:
        return float(np.mean(self.loo_errors_pct))

    @property
    def loo_max_pct(self) -> float:
        return float(np.max(self.loo_errors_pct))

    def bp_at(self, y: float) -> float:
        """Model value at y (callers use predict(), which refuses y outside the range)."""
        if self.method == METHOD_LOCAL:
            ys = [p[0] for p in self.points]
            return float(10 ** np.interp(y, ys, [np.log10(p[1]) for p in self.points]))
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
    order = np.argsort(ys)
    ys, bps, loo = ys[order], bps[order], [loo[i] for i in order]
    return Calibration(degree, tuple(float(c) for c in coeffs), tuple((float(y), int(b)) for y, b in zip(ys, bps)),
                       r2, tuple(float(e) for e in loo), (float(ys.min()), float(ys.max())),
                       (int(bps.min()), int(bps.max())), ladder_name, METHOD_LINEAR if degree == 1 else METHOD_QUADRATIC)


def fit_local(points: Sequence[tuple[float, int]], min_points: int = 3, ladder_name: str = "") -> Calibration:
    """Local (point-to-point) interpolation of log10(bp) against y between neighbouring ladder bands."""
    if len(points) < min_points:
        raise CalibrationError(f"Yerel interpolasyon için en az {min_points} eşlenmiş merdiven bandı gerekir "
                               f"(şu an {len(points)}).")
    pts = sorted((float(y), int(bp)) for y, bp in points)
    ys = np.array([p[0] for p in pts])
    logs = np.log10([p[1] for p in pts])
    if len(set(ys.round(6))) != len(ys):
        raise CalibrationError("İki merdiven bandı aynı konumda.")
    if np.any(np.diff(logs) >= 0):
        raise CalibrationError("Kalibrasyon eğrisi monoton değil (y arttıkça bp azalmalı). Eşlemeyi kontrol edin.")
    loo = []
    for i in range(1, len(ys) - 1):  # interior bands: their neighbours enclose them
        keep = np.arange(len(ys)) != i
        est = 10 ** np.interp(ys[i], ys[keep], logs[keep])
        loo.append(abs(est - pts[i][1]) / pts[i][1] * 100.0)
    bps = [p[1] for p in pts]
    return Calibration(0, (), tuple(pts), None, tuple(float(e) for e in loo), (float(ys[0]), float(ys[-1])),
                       (min(bps), max(bps)), ladder_name, METHOD_LOCAL)


def fit_method(points: Sequence[tuple[float, int]], method: str, min_linear: int = 3, min_quadratic: int = 5,
               ladder_name: str = "") -> Calibration:
    """Calibrate with the named method (METHOD_LOCAL, METHOD_LINEAR or METHOD_QUADRATIC)."""
    if method == METHOD_LOCAL:
        return fit_local(points, min_linear, ladder_name)
    if method == METHOD_LINEAR:
        return fit_calibration(points, 1, min_linear, min_quadratic, ladder_name)
    if method == METHOD_QUADRATIC:
        return fit_calibration(points, 2, min_linear, min_quadratic, ladder_name)
    raise CalibrationError(f"Bilinmeyen kalibrasyon yöntemi: {method!r}")
