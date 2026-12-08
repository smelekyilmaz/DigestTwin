"""Ladder calibration: bp as a function of the band position y (px).

Four methods:
* ``local`` (default in the app): local interpolation, point to point. The bp
  of a band is found by linear interpolation of log10(bp) against y between the
  two ladder bands that enclose it. Exact at the ladder bands, so R² is not
  defined; leave-one-out uses the interior ladder bands only.
* ``linear`` / ``quadratic``: one global polynomial of degree 1 or 2.
* ``southern``: local reciprocal (inverse) relation of Southern (1979),
  (L - L0)(m - m0) = c, fitted locally as in Elder and Southern (1983). See
  ``southern_window`` / ``fit_southern_window`` for the exact formulation.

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
STATUS_FAIL = "tahmin yok (Southern uyumu başarısız)"

METHOD_LOCAL = "local"
METHOD_LINEAR = "linear"
METHOD_QUADRATIC = "quadratic"
METHOD_SOUTHERN = "southern"
METHOD_LABELS = {METHOD_LOCAL: "yerel interpolasyon (noktadan noktaya)", METHOD_LINEAR: "doğrusal",
                 METHOD_QUADRATIC: "2. derece", METHOD_SOUTHERN: "yerel ters ilişki (Southern)"}
METHODS = tuple(METHOD_LABELS)
SOUTHERN_MIN_POINTS = 4  # 3 points solve one window exactly; a 4th is needed so leave-one-out can refit
SOUTHERN_MAX_COND = 1e10  # condition number above which a window solve counts as numerically unstable
SOUTHERN_NOTE = ("Yerel ters ilişki (Southern 1979; yerel uyum: Elder ve Southern 1983): (L − L0)(m − m0) = c. "
                 "Her bant için çevreleyen iki merdiven bandı ve her iki yanda birer komşu (4 nokta) ile "
                 "doğrusallaştırılmış en küçük kareler (L·m = m0·L + L0·m + k); kenarda çevreleyen iki bant + iç "
                 "taraftaki komşu (3 nokta, tam çözüm). m yerine y (px) kullanılır (kayma m0'a katılır). Uyum "
                 "kararsızsa bant için tahmin verilmez.")


def southern_window(ys: Sequence[float], y: float) -> list[int]:
    """Indices of the ladder points used for a band at y (ys sorted ascending, y inside [ys[0], ys[-1]]).

    Two nearest ladder bands on each side (the enclosing pair and one more on each side: 4 points).
    At an edge, where one side has no second band: the enclosing pair and the next band on the inner
    side (3 points)."""
    n = len(ys)
    j = min(max(int(np.searchsorted(ys, y, side="right")) - 1, 0), n - 2)  # ys[j] <= y <= ys[j+1]
    if j - 1 >= 0 and j + 2 <= n - 1:
        return [j - 1, j, j + 1, j + 2]
    if j - 1 < 0:
        return [0, 1, 2]
    return [n - 3, n - 2, n - 1]


def fit_southern_window(points: Sequence[tuple[float, int]], y: float) -> tuple[float | None, str]:
    """Southern (L - L0)(y - y0) = c through 3 (exact) or 4 (least squares) ladder points; bp at y or a reason.

    Formulation: expanding gives L·y = y0·L + L0·y + k with k = c - L0·y0, which is linear in (y0, L0, k).
    It is solved with numpy least squares on normalised values (L / max L, y centred and scaled), so with 3
    points it is the exact solution and with 4 points it minimises the residuals of L·y (algebraic least
    squares). This is not claimed to be the same weighting as Schaffer and Sederoff (1981).
    The fit is rejected (bp None) when the system is singular or ill-conditioned, when c <= 0 (bp would not
    fall with y), when the pole y0 is not above the window (m > m0 must hold), or when the bp at y is not
    between the bp of the two enclosing ladder bands."""
    ys = np.array([p[0] for p in points], dtype=float)
    ls = np.array([p[1] for p in points], dtype=float)
    l_scale, y_mid, y_scale = ls.max(), ys.mean(), (ys.max() - ys.min()) or 1.0
    ln, yn, ynew = ls / l_scale, (ys - y_mid) / y_scale, (y - y_mid) / y_scale
    a = np.column_stack([ln, yn, np.ones_like(ln)])
    sol, _, rank, sv = np.linalg.lstsq(a, ln * yn, rcond=None)
    if rank < 3 or not np.all(np.isfinite(sol)):
        return None, "tekil denklem sistemi"
    if sv[-1] == 0 or sv[0] / sv[-1] > SOUTHERN_MAX_COND:
        return None, "denklem sistemi kötü koşullu"
    y0, l0, k = (float(v) for v in sol)
    c = k + l0 * y0
    if c <= 0:
        return None, "c ≤ 0: eğri y arttıkça azalmıyor"
    if y0 >= yn.min():
        return None, "m0 (kutup) pencerenin üstünde değil"
    est = (l0 + c / (ynew - y0)) * l_scale
    order = np.argsort(ys)
    ys_s, ls_s = ys[order], ls[order]
    j = min(max(int(np.searchsorted(ys_s, y, side="right")) - 1, 0), len(ys_s) - 2)
    lo, hi = sorted((ls_s[j], ls_s[j + 1]))
    if not np.isfinite(est) or not (lo - 1e-9 * hi <= est <= hi + 1e-9 * hi):
        return None, "tahmin çevreleyen merdiven bantlarının arasında değil"
    return float(est), ""


@dataclass(frozen=True)
class Calibration:
    degree: int  # polynomial degree; 0 for local methods
    coeffs: tuple[float, ...]  # numpy.polyfit order (highest power first): log10(bp) = poly(y); empty for local
    points: tuple[tuple[float, int], ...]  # (y, bp), sorted by y
    r2: float | None  # None for local methods (no single global curve)
    loo_errors_pct: tuple[float, ...]
    y_range: tuple[float, float]
    bp_range: tuple[int, int]
    ladder_name: str = ""
    method: str = METHOD_LINEAR
    loo_failed: int = 0  # leave-one-out bands without a prediction (Southern fit rejected)

    @property
    def label(self) -> str:
        return METHOD_LABELS[self.method]

    @property
    def r2_text(self) -> str:
        if self.method == METHOD_SOUTHERN:
            return "R²: tanımsız (yerel uyumlar, tek küresel eğri yok)"
        return "R²: tanımsız (interpolasyon merdiven noktalarından geçer)" if self.r2 is None else f"R² = {self.r2:.4f}"

    @property
    def loo_mean_pct(self) -> float:
        return float(np.mean(self.loo_errors_pct))

    @property
    def loo_max_pct(self) -> float:
        return float(np.max(self.loo_errors_pct))

    def southern(self, y: float) -> tuple[float | None, str]:
        """Southern estimate at y with the window rule of southern_window (bp or None, reason)."""
        ys = [p[0] for p in self.points]
        return fit_southern_window([self.points[i] for i in southern_window(ys, y)], y)

    def bp_at(self, y: float) -> float:
        """Model value at y (callers use predict(), which refuses y outside the range); NaN if a Southern fit fails."""
        if self.method == METHOD_SOUTHERN:
            bp, _ = self.southern(y)
            return float("nan") if bp is None else bp
        if self.method == METHOD_LOCAL:
            ys = [p[0] for p in self.points]
            return float(10 ** np.interp(y, ys, [np.log10(p[1]) for p in self.points]))
        return float(10 ** np.polyval(self.coeffs, y))

    def predict(self, y: float) -> tuple[float | None, str]:
        lo, hi = self.y_range
        if not lo <= y <= hi:
            return None, STATUS_OUT
        if self.method == METHOD_SOUTHERN:
            bp, why = self.southern(y)
            return (bp, STATUS_IN) if bp is not None else (None, f"{STATUS_FAIL}: {why}")
        return self.bp_at(y), STATUS_IN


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


def fit_southern(points: Sequence[tuple[float, int]], ladder_name: str = "") -> Calibration:
    """Local reciprocal relation (Southern); predictions are made per band in Calibration.southern().

    Needs >= SOUTHERN_MIN_POINTS ladder bands. Leave-one-out: each interior band is left out and predicted
    from the others with the same window rule; rejected fits are counted in loo_failed, not scored."""
    if len(points) < SOUTHERN_MIN_POINTS:
        raise CalibrationError(f"Yerel ters ilişki (Southern) için en az {SOUTHERN_MIN_POINTS} eşlenmiş merdiven "
                               f"bandı gerekir (şu an {len(points)}).")
    pts = sorted((float(y), int(bp)) for y, bp in points)
    ys = np.array([p[0] for p in pts])
    if len(set(ys.round(6))) != len(ys):
        raise CalibrationError("İki merdiven bandı aynı konumda.")
    if any(a[1] <= b[1] for a, b in zip(pts, pts[1:])):
        raise CalibrationError("Kalibrasyon eğrisi monoton değil (y arttıkça bp azalmalı). Eşlemeyi kontrol edin.")
    loo, failed = [], 0
    for i in range(1, len(pts) - 1):
        rest = pts[:i] + pts[i + 1:]
        est, _ = fit_southern_window([rest[k] for k in southern_window([p[0] for p in rest], pts[i][0])], pts[i][0])
        if est is None:
            failed += 1
        else:
            loo.append(abs(est - pts[i][1]) / pts[i][1] * 100.0)
    if not loo:
        raise CalibrationError("Yerel ters ilişki (Southern): bırak-birini-dışarıda hatası hiçbir bantta hesaplanamadı "
                               "(uyumlar kararsız).")
    bps = [p[1] for p in pts]
    return Calibration(0, (), tuple(pts), None, tuple(float(e) for e in loo), (float(ys[0]), float(ys[-1])),
                       (min(bps), max(bps)), ladder_name, METHOD_SOUTHERN, failed)


def fit_method(points: Sequence[tuple[float, int]], method: str, min_linear: int = 3, min_quadratic: int = 5,
               ladder_name: str = "") -> Calibration:
    """Calibrate with the named method (METHOD_LOCAL, METHOD_LINEAR, METHOD_QUADRATIC or METHOD_SOUTHERN)."""
    if method == METHOD_SOUTHERN:
        return fit_southern(points, ladder_name)
    if method == METHOD_LOCAL:
        return fit_local(points, min_linear, ladder_name)
    if method == METHOD_LINEAR:
        return fit_calibration(points, 1, min_linear, min_quadratic, ladder_name)
    if method == METHOD_QUADRATIC:
        return fit_calibration(points, 2, min_linear, min_quadratic, ladder_name)
    raise CalibrationError(f"Bilinmeyen kalibrasyon yöntemi: {method!r}")
