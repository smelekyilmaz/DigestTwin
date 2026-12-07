"""Linear restriction map (matplotlib) with non-overlapping labels."""

from __future__ import annotations

from collections.abc import Sequence

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.figure import Figure  # noqa: E402

from digesttwin.models import CutSite  # noqa: E402

FIG_WIDTH_IN = 10.0
CHAR_WIDTH_IN = 0.075  # approx. width of one character at fontsize 8
MAX_LABELLED_CUTS = 60
MAX_LEVELS = 12


def assign_label_levels(positions: Sequence[float], widths: Sequence[float], gap: float) -> list[int]:
    """Greedy row assignment so that labels on the same row do not overlap.

    ``positions`` are label centres and ``widths`` label widths in data units,
    both sorted by position. Returns the row index (0 = closest to the bar).
    """
    row_right_edges: list[float] = []
    levels: list[int] = []
    for centre, width in zip(positions, widths):
        left, right = centre - width / 2, centre + width / 2
        for row, edge in enumerate(row_right_edges):
            if left > edge + gap:
                row_right_edges[row] = right
                levels.append(row)
                break
        else:
            row_right_edges.append(right)
            levels.append(len(row_right_edges) - 1)
    return levels


def draw_linear_map(length: int, cut_sites: Sequence[CutSite], circular: bool = False) -> Figure:
    """Draw the DNA as a bar with a tick at each cut and a label per cut."""
    labelled = len(cut_sites) <= MAX_LABELLED_CUTS
    labels = [f"{'/'.join(s.enzymes)} {s.position}" for s in cut_sites]
    data_per_inch = length / (FIG_WIDTH_IN * 0.9)
    widths = [len(t) * CHAR_WIDTH_IN * data_per_inch for t in labels]
    levels = assign_label_levels([s.position for s in cut_sites], widths, gap=0.1 * data_per_inch) if labelled else []
    n_levels = min(max(levels, default=0) + 1, MAX_LEVELS)

    fig, ax = plt.subplots(figsize=(FIG_WIDTH_IN, 1.4 + 0.28 * n_levels))
    ax.hlines(0, 0, length, color="#4c78a8", linewidth=6)
    for site, text, level in zip(cut_sites, labels, levels or [0] * len(cut_sites)):
        ax.vlines(site.position, -0.25, 0.25, color="#e45756", linewidth=1.5)
        if labelled:
            y = 0.45 + 0.35 * min(level, MAX_LEVELS - 1)
            ax.plot([site.position, site.position], [0.25, y - 0.05], color="#888888", linewidth=0.6)
            ax.text(site.position, y, text, ha="center", va="bottom", fontsize=8)
    ax.set_xlim(-0.02 * length, 1.02 * length)
    ax.set_ylim(-0.8, 0.6 + 0.35 * n_levels)
    ax.set_yticks([])
    for side in ("left", "right", "top"):
        ax.spines[side].set_visible(False)
    xlabel = "Konum (bp)"
    if circular:
        xlabel += " — halkasal DNA başlangıç noktasından açılarak doğrusal gösterildi"
    if not labelled:
        xlabel += f" — {len(cut_sites)} kesim: etiketler tabloda"
    ax.set_xlabel(xlabel)
    ax.text(0, -0.6, "1", ha="center", fontsize=8)
    ax.text(length, -0.6, str(length), ha="center", fontsize=8)
    fig.tight_layout()
    return fig
