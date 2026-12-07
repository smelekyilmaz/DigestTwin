"""Figures of Module 04: annotated image with caption, calibration plot."""

from __future__ import annotations

import io

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.figure import Figure  # noqa: E402

from digesttwin.image.analysis import RealGelAnalysis  # noqa: E402
from digesttwin.image.calibration import STATUS_IN  # noqa: E402
from digesttwin.image.synthetic import TEST_LADDER_TAG  # noqa: E402


def is_test_ladder(name: str | None) -> bool:
    return bool(name) and TEST_LADDER_TAG in str(name)


def caption_for(analysis: RealGelAnalysis) -> str:
    parts = [f"Veri: {analysis.data_label}"]
    if analysis.ladder is not None:
        parts.append(f"Merdiven: {analysis.ladder.name}")
        if is_test_ladder(analysis.ladder.name):
            parts.append(f"{TEST_LADDER_TAG}")
    return " · ".join(parts)


def image_figure(rgb: np.ndarray, caption: str) -> Figure:
    h, w = rgb.shape[:2]
    fig, ax = plt.subplots(figsize=(max(3.0, w / 100), h / 100 + 0.5))
    ax.imshow(rgb, interpolation="nearest")
    ax.set_axis_off()
    fig.text(0.01, 0.01, caption, fontsize=6, color="#b35c00", ha="left", va="bottom")
    fig.tight_layout(pad=0.2)
    return fig


def calibration_figure(analysis: RealGelAnalysis) -> Figure:
    cal = analysis.calibration
    fig, ax = plt.subplots(figsize=(5.5, 3.6))
    if cal is None:
        ax.text(0.5, 0.5, "Kalibrasyon yok", ha="center", va="center")
        ax.set_axis_off()
        return fig
    ys = np.array([p[0] for p in cal.points])
    bps = np.array([p[1] for p in cal.points])
    grid = np.linspace(cal.y_range[0], cal.y_range[1], 200)
    ax.plot(grid, [cal.bp_at(y) for y in grid], color="#1f77b4", label=f"{'doğrusal' if cal.degree == 1 else '2. derece'} uyum")
    ax.scatter(ys, bps, color="#ff7f0e", zorder=3, label="merdiven bantları")
    inside = [(b.y, analysis.estimate(b)) for b in analysis.bands if b.lane != analysis.ladder_lane]
    pts = [(y, bp) for y, (bp, st) in inside if st == STATUS_IN and bp]
    if pts:
        ax.scatter(*zip(*pts), marker="x", color="#2ca02c", zorder=4, label="örnek bantlar (tahmin)")
    ax.set_yscale("log")
    ax.set_xlabel("y (piksel, işlenmiş görüntü)")
    ax.set_ylabel("bp (log ölçek)")
    title = f"Kalibrasyon — {cal.ladder_name}"
    ax.set_title(title, fontsize=8)
    ax.text(0.98, 0.97, f"R² = {cal.r2:.4f}\nLOO hata: ort. {cal.loo_mean_pct:.2f} %, en büyük {cal.loo_max_pct:.2f} %\n"
            f"aralık: {cal.bp_range[0]}–{cal.bp_range[1]} bp", transform=ax.transAxes, ha="right", va="top", fontsize=7)
    if is_test_ladder(cal.ladder_name):
        ax.text(0.02, 0.03, TEST_LADDER_TAG, transform=ax.transAxes, color="#d62728", fontsize=9, fontweight="bold")
    ax.legend(fontsize=6, loc="lower left", bbox_to_anchor=(0.0, 0.08))
    fig.tight_layout()
    return fig


def figure_png(fig: Figure, dpi: int = 150) -> bytes:
    buffer = io.BytesIO()
    fig.savefig(buffer, format="png", dpi=dpi)
    return buffer.getvalue()
