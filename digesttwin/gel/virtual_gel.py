"""Virtual agarose gel: migration model, co-migration, drawing.

Migration model (a visualisation model, not physics):

    d = a - b * log10(bp)

d is the relative migration distance (0 = well, 1 = end of gel; not mm).
The scale is fixed by two end points: the largest bp of the scale sits at
d_top, the smallest at d_bottom:

    b = (d_bottom - d_top) / (log10(bp_max) - log10(bp_min))
    a = d_top + b * log10(bp_max)

Scale end points: the selected ladder's largest and smallest band, or (no
ladder) the visible range of config/fitness.yaml. Fragments outside the scale
are flagged and drawn as edge markers, never given a position.

Co-migration: in one lane, fragments are sorted by size; a fragment whose
|log10| difference to the previous one is below the threshold joins the same
band (chain rule: the two ends of a long chain may differ by more than the
threshold). The band is drawn at the mean d of its members. Band intensity is
not modelled.

Agarose %, voltage, run time, DNA amount, supercoiled DNA and band intensity
are not modelled. An uncut circular molecule gets no band.
"""

from __future__ import annotations

import io
import math
import textwrap
from collections.abc import Sequence
from dataclasses import asdict, dataclass, field, replace
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402
import yaml  # noqa: E402
from matplotlib.figure import Figure  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402

from digesttwin.exceptions import ConfigError  # noqa: E402
from digesttwin.gel.ladders import Ladder  # noqa: E402

DEFAULT_GEL_CONFIG = Path(__file__).resolve().parents[2] / "config" / "gel.yaml"

SOURCE_DIGEST = "Modül 01 seçimi"
SOURCE_GA = "GA önerisi"
SOURCE_ALTERNATIVE = "alternatif"
SOURCE_LADDER = "merdiven"
SOURCE_REFERENCE = "referans"
LANE_SOURCES = (SOURCE_DIGEST, SOURCE_GA, SOURCE_ALTERNATIVE, SOURCE_LADDER, SOURCE_REFERENCE)

NOTE_UNCUT_CIRCULAR = "kesilmemiş halkasal DNA — süper sarmal göç modellenmiyor"
FLAG_IN = "aralık içinde"
FLAG_ABOVE = "aralık dışı — büyük (üst kenar)"
FLAG_BELOW = "aralık dışı — küçük (alt kenar)"
LIMITATION_NOTE = (
    "Bu görüntü teorik bir jel simülasyonudur. Agaroz konsantrasyonu, voltaj, çalışma süresi, DNA miktarı, "
    "süper sarmal DNA davranışı ve bant yoğunluğu modellenmemektedir."
)


@dataclass(frozen=True)
class Lane:
    name: str
    fragments: tuple[int, ...]
    source: str
    enzymes: tuple[str, ...] = ()
    note: str | None = None  # e.g. NOTE_UNCUT_CIRCULAR

    def __post_init__(self) -> None:
        if self.source not in LANE_SOURCES:
            raise ValueError(f"Geçersiz şerit kaynağı: {self.source!r}")
        if any(f <= 0 for f in self.fragments):
            raise ValueError("Parça uzunlukları pozitif olmalı.")


@dataclass(frozen=True)
class GelConfig:
    d_top: float = 0.08
    d_bottom: float = 0.92
    comigration_log10_threshold: float = 0.02

    def __post_init__(self) -> None:
        if not 0 <= self.d_top < self.d_bottom <= 1:
            raise ConfigError("Jel kenarları geçersiz: 0 ≤ d_top < d_bottom ≤ 1 olmalı.")
        if self.comigration_log10_threshold < 0:
            raise ConfigError("Birlikte göç eşiği negatif olamaz.")


@dataclass(frozen=True)
class GelVisual:
    """Display-only settings; never change computed positions."""

    brightness: float = 1.0
    contrast: float = 1.0
    show_band_labels: bool = False
    dpi: int = 300
    height_in: float = 6.0
    screen_height_in: float = 3.6  # on-screen copy only (shorter; same positions); the PNG download uses height_in
    screen_aspect: float = 1.85  # on-screen copy: width / height, so that it fills the gel card
    screen_max_lane_in: float = 1.4  # on-screen copy: widest lane when there are few lanes
    fixed_width_in: float = 0.0  # 0 = width from the number of lanes; > 0 = this width (drawing only)
    lane_width_in: float = 0.9
    min_width_in: float = 4.0
    background: str = "#0d1117"
    well_color: str = "#3a4048"
    band_color: str = "#e9f6ff"
    text_color: str = "#c9d1d9"
    marker_color: str = "#ffb454"
    band_thickness: float = 0.012


def load_gel_settings(path: str | Path = DEFAULT_GEL_CONFIG) -> tuple[GelConfig, GelVisual]:
    try:
        data = yaml.safe_load(Path(path).read_text(encoding="utf-8")) or {}
        m, v = data["model"], data.get("visual") or {}
        cfg = GelConfig(float(m["d_top"]), float(m["d_bottom"]), float(m["comigration_log10_threshold"]))
        known = {f for f in GelVisual.__dataclass_fields__}
        visual = GelVisual(**{k: val for k, val in v.items() if k in known})
        return cfg, visual
    except (OSError, yaml.YAMLError, KeyError, TypeError, ValueError) as exc:
        raise ConfigError(f"gel.yaml okunamadı: {exc}") from exc


@dataclass(frozen=True)
class GelScale:
    a: float
    b: float
    bp_max: float
    bp_min: float
    d_top: float
    d_bottom: float
    source: str

    @classmethod
    def from_range(cls, bp_max: float, bp_min: float, cfg: GelConfig, source: str) -> "GelScale":
        if not 0 < bp_min < bp_max:
            raise ConfigError("Ölçek aralığı geçersiz: 0 < en küçük bp < en büyük bp olmalı.")
        b = (cfg.d_bottom - cfg.d_top) / (math.log10(bp_max) - math.log10(bp_min))
        a = cfg.d_top + b * math.log10(bp_max)
        return cls(a, b, float(bp_max), float(bp_min), cfg.d_top, cfg.d_bottom, source)

    def distance(self, bp: float) -> float:
        """d = a - b*log10(bp); valid only for bp inside [bp_min, bp_max]."""
        return self.a - self.b * math.log10(bp)

    def flag(self, bp: float) -> str:
        if bp > self.bp_max:
            return FLAG_ABOVE
        if bp < self.bp_min:
            return FLAG_BELOW
        return FLAG_IN


def scale_for(ladder: Ladder | None, cfg: GelConfig, visible_range: tuple[float, float], range_source: str) -> GelScale:
    """Scale from the ladder ends, or from the visible range when there is no ladder."""
    if ladder is not None:
        return GelScale.from_range(max(ladder.bands_bp), min(ladder.bands_bp), cfg,
                                   f"Merdiven: {ladder.name} (en büyük/en küçük bant; kaynak: {ladder.source})")
    lo, hi = visible_range
    return GelScale.from_range(hi, lo, cfg, f"Merdiven yok — görünür aralık {lo:g}–{hi:g} bp ({range_source})")


@dataclass(frozen=True)
class Band:
    d: float
    members: tuple[int, ...]  # fragment sizes (bp), largest first
    number: int  # 1-based within the lane


@dataclass(frozen=True)
class LaneLayout:
    lane: Lane
    bands: tuple[Band, ...]
    above: tuple[int, ...]  # fragments larger than the scale
    below: tuple[int, ...]  # fragments smaller than the scale


def group_comigrating(sizes: Sequence[int], threshold: float) -> list[tuple[int, ...]]:
    """Chain grouping: neighbours (sorted, largest first) closer than threshold in log10 share a band."""
    groups: list[list[int]] = []
    for size in sorted(sizes, reverse=True):
        if groups and math.log10(groups[-1][-1]) - math.log10(size) < threshold:
            groups[-1].append(size)
        else:
            groups.append([size])
    return [tuple(g) for g in groups]


def layout_lane(lane: Lane, scale: GelScale, cfg: GelConfig) -> LaneLayout:
    inside = [f for f in lane.fragments if scale.flag(f) == FLAG_IN]
    above = tuple(sorted((f for f in lane.fragments if scale.flag(f) == FLAG_ABOVE), reverse=True))
    below = tuple(sorted((f for f in lane.fragments if scale.flag(f) == FLAG_BELOW), reverse=True))
    bands = tuple(
        Band(sum(scale.distance(m) for m in group) / len(group), group, i)
        for i, group in enumerate(group_comigrating(inside, cfg.comigration_log10_threshold), start=1)
    )
    return LaneLayout(lane, bands, above, below)


@dataclass(frozen=True)
class GelResult:
    layouts: tuple[LaneLayout, ...]
    scale: GelScale
    cfg: GelConfig
    ladder: Ladder | None
    params: dict = field(default_factory=dict)

    def table(self) -> pd.DataFrame:
        """One row per fragment (or one row for a lane without fragments)."""
        rows = []
        for order, lay in enumerate(self.layouts, start=1):
            base = {"Sıra": order, "Şerit": lay.lane.name, "Kaynak": lay.lane.source,
                    "Enzimler": ", ".join(lay.lane.enzymes) or "—"}
            if not lay.lane.fragments:
                rows.append({**base, "Parça (bp)": None, "Göç mesafesi (göreli)": None, "Bant no": None,
                             "Birlikte göç": "", "Aralık": "", "Not": lay.lane.note or "parça yok"})
                continue
            for band in lay.bands:
                for size in band.members:
                    together = (f"birlikte göç edebilir (bant {band.number}: "
                                f"{' + '.join(str(m) for m in band.members)} bp)") if len(band.members) > 1 else ""
                    rows.append({**base, "Parça (bp)": size, "Göç mesafesi (göreli)": round(self.scale.distance(size), 4),
                                 "Bant no": band.number, "Birlikte göç": together, "Aralık": FLAG_IN, "Not": lay.lane.note or ""})
            for size in (*lay.above, *lay.below):
                rows.append({**base, "Parça (bp)": size, "Göç mesafesi (göreli)": None, "Bant no": None,
                             "Birlikte göç": "", "Aralık": self.scale.flag(size),
                             "Not": "konum güvenilir değil (ölçek dışı)"})
        return pd.DataFrame(rows, columns=["Sıra", "Şerit", "Kaynak", "Enzimler", "Parça (bp)", "Göç mesafesi (göreli)",
                                           "Bant no", "Birlikte göç", "Aralık", "Not"])

    def summary(self) -> list[dict]:
        return [{"Şerit": lay.lane.name, "Parça sayısı": len(lay.lane.fragments), "Bant sayısı": len(lay.bands),
                 "Aralık dışı": len(lay.above) + len(lay.below)} for lay in self.layouts]


def compute_gel(lanes: Sequence[Lane], ladder: Ladder | None, cfg: GelConfig,
                visible_range: tuple[float, float], range_source: str) -> GelResult:
    """Compute band positions. The ladder (if any) becomes the first lane."""
    scale = scale_for(ladder, cfg, visible_range, range_source)
    all_lanes = list(lanes)
    if ladder is not None:
        all_lanes.insert(0, Lane(ladder.name, ladder.bands_bp, SOURCE_LADDER))
    layouts = tuple(layout_lane(lane, scale, cfg) for lane in all_lanes)
    params = {
        "model": "d = a − b·log10(bp); d göreli (0 = kuyucuk, 1 = jel sonu)",
        "a": scale.a, "b": scale.b, "d_top": cfg.d_top, "d_bottom": cfg.d_bottom,
        "scale": {"bp_max": scale.bp_max, "bp_min": scale.bp_min, "source": scale.source},
        "comigration_log10_threshold": cfg.comigration_log10_threshold,
        "ladder": None if ladder is None else {"name": ladder.name, "bands_bp": list(ladder.bands_bp), "source": ladder.source},
        "lanes": [{"order": i, **asdict(lay.lane), "bands": len(lay.bands)} for i, lay in enumerate(layouts, start=1)],
        "limitations": LIMITATION_NOTE,
    }
    return GelResult(layouts, scale, cfg, ladder, params)


def _band_alpha(visual: GelVisual) -> tuple[float, float]:
    """(core alpha, glow alpha) from brightness/contrast — display only."""
    core = min(1.0, max(0.05, 0.85 * visual.brightness))
    glow = min(0.6, max(0.0, 0.25 * visual.brightness / max(visual.contrast, 0.1)))
    return core, glow


def scale_ticks(scale: GelScale, min_gap: float = 0.05) -> list[float]:
    """bp values (1-2-5 series) inside the scale range for the bp axis, at least ``min_gap`` apart in d."""
    lo_exp, hi_exp = math.floor(math.log10(scale.bp_min)), math.ceil(math.log10(scale.bp_max))
    values = sorted((m * 10 ** e for e in range(lo_exp, hi_exp + 1) for m in (1, 2, 5)
                     if scale.bp_min <= m * 10 ** e <= scale.bp_max), reverse=True)
    ticks: list[float] = []
    for v in values:
        if not ticks or abs(scale.distance(v) - scale.distance(ticks[-1])) >= min_gap:
            ticks.append(v)
    return ticks


def screen_visual(result: GelResult, visual: GelVisual) -> GelVisual:
    """Settings of the on-screen copy: shorter (screen_height_in) and as wide as screen_aspect asks, with wider lanes
    when there are few. Drawing only: the bands keep their computed d values, so their order and relative vertical
    positions are the same as in the PNG download."""
    n = max(1, len(result.layouts))
    auto = max(visual.min_width_in, visual.lane_width_in * n + 1.6)
    width = max(auto, visual.screen_height_in * visual.screen_aspect)
    lane = min(visual.screen_max_lane_in, max(visual.lane_width_in, (width - 1.6) / n))
    return replace(visual, height_in=visual.screen_height_in, fixed_width_in=width, lane_width_in=lane)


def draw_gel(result: GelResult, visual: GelVisual | None = None) -> Figure:
    """Draw the gel. Positions come from ``result``; ``visual`` only changes appearance."""
    visual = visual or GelVisual()
    n = max(1, len(result.layouts))
    width = visual.fixed_width_in or max(visual.min_width_in, visual.lane_width_in * n + 1.6)
    fig, ax = plt.subplots(figsize=(width, visual.height_in))
    fig.patch.set_facecolor(visual.background)
    ax.set_facecolor(visual.background)
    # Drawing only: lanes are centred (equal free space left and right, ladder labels fit on the left).
    span = width / visual.lane_width_in
    left, right = n / 2 - span / 2, n / 2 + span / 2
    # Drawing only: the ladder lane shows the ladder's short name (config/ladders.yaml "kisa_ad"), if it has one.
    shown = [result.ladder.gel_label if (lay.lane.source == SOURCE_LADDER and result.ladder is not None) else lay.lane.name
             for lay in result.layouts]
    names = [textwrap.wrap(name, 14)[:3] or [""] for name in shown]
    lines = max((len(w) for w in names), default=1)
    ax.set_xlim(left, right)
    ax.set_ylim(1.12, -0.05 - 0.032 * lines)  # room for the lane names above the wells and two footer lines
    ax.set_xticks([])
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_visible(False)

    core_alpha, glow_alpha = _band_alpha(visual)
    half = 0.36
    label_bp = visual.show_band_labels or result.ladder is None  # without a ladder the bands carry their bp
    for i, lay in enumerate(result.layouts):
        x = i + 0.5
        ax.add_patch(Rectangle((x - half, 0.0), 2 * half, 0.025, color=visual.well_color))
        ax.text(x, -0.012, "\n".join(names[i]), ha="center", va="bottom", fontsize=7, color=visual.text_color,
                linespacing=1.1)
        for band in lay.bands:
            t = visual.band_thickness
            if glow_alpha > 0:
                ax.add_patch(Rectangle((x - half - 0.02, band.d - t * 1.4), 2 * half + 0.04, t * 2.8,
                                       color=visual.band_color, alpha=glow_alpha, linewidth=0))
            ax.add_patch(Rectangle((x - half, band.d - t / 2), 2 * half, t, color=visual.band_color,
                                   alpha=core_alpha, linewidth=0))
            if lay.lane.source == SOURCE_LADDER:
                ax.text(-0.05, band.d, str(band.members[0]), ha="right", va="center", fontsize=6, color=visual.text_color)
            elif label_bp:
                ax.text(x + half + 0.03, band.d, "+".join(str(m) for m in band.members), ha="left", va="center",
                        fontsize=5, color=visual.text_color)
        if lay.above:
            ax.text(x, result.scale.d_top - 0.035, f"▲ {len(lay.above)}", ha="center", va="center",
                    fontsize=7, color=visual.marker_color)
        if lay.below:
            ax.text(x, result.scale.d_bottom + 0.035, f"▼ {len(lay.below)}", ha="center", va="center",
                    fontsize=7, color=visual.marker_color)
        if lay.lane.note:
            ax.text(x, 0.5, lay.lane.note, ha="center", va="center", fontsize=6, color=visual.marker_color,
                    rotation=90, wrap=True)

    # bp axis on the left edge: the same model d = a − b·log10(bp), only inside the scale range (drawing only)
    axis_x = left + 0.42
    ax.plot([axis_x, axis_x], [result.scale.d_top, result.scale.d_bottom], color=visual.well_color, linewidth=0.6)
    for bp in scale_ticks(result.scale):
        d = result.scale.distance(bp)
        ax.plot([axis_x, axis_x + 0.07], [d, d], color=visual.text_color, linewidth=0.5, alpha=0.7)
        ax.text(axis_x - 0.03, d, f"{bp:g}", ha="right", va="center", fontsize=5.5, color=visual.text_color, alpha=0.8)
    ax.text(axis_x, result.scale.d_top - 0.035, "bp", ha="center", va="center", fontsize=6, color=visual.text_color)

    # footer: two separate lines below the gel, so the two texts never overlap
    ax.text(right - 0.1, 1.035, "SİMÜLASYON", ha="right", va="top", fontsize=9, fontweight="bold",
            color=visual.marker_color)
    ax.text(left + 0.1, 1.085, f"d = a − b·log10(bp) · ölçek: {result.scale.bp_max:g}–{result.scale.bp_min:g} bp"
            f"{'' if result.ladder else ' (merdiven yok)'} · ▲/▼ = ölçek dışı parça",
            ha="left", va="top", fontsize=5, color=visual.text_color)
    fig.tight_layout(pad=0.4)
    return fig


def png_bytes(fig: Figure, dpi: int = 300) -> bytes:
    buffer = io.BytesIO()
    fig.savefig(buffer, format="png", dpi=dpi, facecolor=fig.get_facecolor())
    return buffer.getvalue()
