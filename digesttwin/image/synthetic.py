"""Seeded synthetic gel images with an automatic label file.

SYNTHETIC DATA: these images are produced from the Stage 3 migration model
(d = a − b·log10(bp)) and do NOT replace real gel photographs. They exist to
develop and regression-test the image pipeline. The label always says
"sentetik" and the ladder is the test ladder (fake values) from
tests/fixtures/test_ladder.yaml.

Geometry: the gel area runs from GEL_TOP to height − GEL_BOTTOM pixels;
relative distance d maps linearly onto it. Wells are drawn above the gel area.
Fragments outside the ladder range are not drawn (noted in the label).
Fragments that co-migrate (Stage 3 rule) form one labelled band.
"""

from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

import cv2
import numpy as np

from digesttwin.gel.ladders import Ladder, load_ladders
from digesttwin.gel.virtual_gel import FLAG_IN, GelConfig, GelScale, group_comigrating
from digesttwin.image.labels import LABEL_SYNTHETIC, GelLabel, LabelBand, LabelLane
from digesttwin.image.loader import encode_png

TEST_LADDER_PATH = Path(__file__).resolve().parents[2] / "tests" / "fixtures" / "test_ladder.yaml"
TEST_LADDER_NAME = "TEST MERDİVENİ — gerçek değil (8 bant)"
TEST_LADDER_TAG = "TEST MERDİVENİ — gerçek değil"
SYNTHETIC_SOURCE = "sentetik — DigestTwin synthetic.py; gerçek jel verisi yerine geçmez"

HEIGHT = 480
GEL_TOP = 20
GEL_BOTTOM = 10
MARGIN_X = 30
LANE_WIDTH = 44
LANE_GAP = 22
BAND_SIGMA = 2.5
MIN_SEPARATION_PX = 12  # random lanes: neighbouring bands at least this far apart


@dataclass(frozen=True)
class SyntheticSettings:
    seed: int = 0
    noise_sd: float = 0.03
    blur_sigma: float = 1.2
    gradient: float = 0.10
    rotation_deg: float = 0.0
    invert: bool = False  # dark bands on light background
    random_lanes: int = 3


@dataclass(frozen=True)
class SyntheticGel:
    png: bytes
    image: np.ndarray  # float [0, 1] as saved (after rotation / inversion)
    label: GelLabel
    name: str


def load_test_ladder() -> Ladder:
    ladder = load_ladders(TEST_LADDER_PATH).get(TEST_LADDER_NAME)
    if ladder is None:
        raise RuntimeError("Test merdiveni tests/fixtures/test_ladder.yaml içinde bulunamadı.")
    return ladder


def y_of(scale: GelScale, bp: float) -> float:
    return GEL_TOP + scale.distance(bp) * (HEIGHT - GEL_TOP - GEL_BOTTOM)


def _random_lane(rng: np.random.Generator, scale: GelScale) -> tuple[int, ...]:
    lo, hi = math.log10(scale.bp_min * 1.15), math.log10(scale.bp_max / 1.15)
    count = int(rng.integers(2, 6))
    for _ in range(200):
        sizes = sorted({int(round(10 ** rng.uniform(lo, hi))) for _ in range(count)}, reverse=True)
        ys = [y_of(scale, s) for s in sizes]
        if len(sizes) == count and all(b - a >= MIN_SEPARATION_PX for a, b in zip(ys, ys[1:])):
            return tuple(sizes)
    return tuple(sizes[:1])


def generate(settings: SyntheticSettings, lanes: Sequence[tuple[str, Sequence[int]]] | None = None,
             ladder: Ladder | None = None, cfg: GelConfig | None = None, dna: str = "",
             enzymes: Sequence[str] = ()) -> SyntheticGel:
    """Synthetic gel: ladder lane first, then ``lanes`` (name, fragments) or seeded random lanes."""
    rng = np.random.default_rng(settings.seed)
    ladder = ladder or load_test_ladder()
    cfg = cfg or GelConfig()
    scale = GelScale.from_range(max(ladder.bands_bp), min(ladder.bands_bp), cfg, f"Merdiven: {ladder.name}")
    notes = [SYNTHETIC_SOURCE, f"seed={settings.seed}, gürültü SS={settings.noise_sd}, bulanıklık={settings.blur_sigma}, "
             f"eğim={settings.gradient}, döndürme={settings.rotation_deg}°, ters renk={'evet' if settings.invert else 'hayır'}"]
    if lanes is None:
        sample = [(f"Örnek {i}", _random_lane(rng, scale)) for i in range(1, settings.random_lanes + 1)]
        notes.append("Örnek şeritler seed'e bağlı rastgele parçalardır.")
    else:
        sample = [(name, tuple(int(f) for f in frags)) for name, frags in lanes]
    all_lanes = [(ladder.name, tuple(ladder.bands_bp))] + sample

    width = 2 * MARGIN_X + len(all_lanes) * LANE_WIDTH + (len(all_lanes) - 1) * LANE_GAP
    yy, xx = np.mgrid[0:HEIGHT, 0:width].astype(np.float32)
    img = 0.08 + settings.gradient * (0.5 * xx / width + 0.5 * yy / HEIGHT)
    label_lanes: list[LabelLane] = []
    for i, (name, frags) in enumerate(all_lanes):
        x0 = MARGIN_X + i * (LANE_WIDTH + LANE_GAP)
        x1 = x0 + LANE_WIDTH
        xw = np.clip((xx[0] - x0) / 2.0, 0, 1) * np.clip((x1 - xx[0]) / 2.0, 0, 1)
        img[8:16, x0:x1] += 0.25  # well (above the analysed gel area)
        inside = [f for f in frags if scale.flag(f) == FLAG_IN]
        skipped = [f for f in frags if scale.flag(f) != FLAG_IN]
        if skipped:
            notes.append(f"{name}: ölçek dışı parçalar çizilmedi: {', '.join(map(str, skipped))} bp")
        bands = []
        for group in group_comigrating(inside, cfg.comigration_log10_threshold):
            ys = [y_of(scale, f) for f in group]
            for y in ys:
                amp = 0.7 if i == 0 else float(rng.uniform(0.55, 0.85))
                img += amp * np.exp(-0.5 * ((yy[:, :1] - y) / BAND_SIGMA) ** 2) * xw[None, :]
            bands.append(LabelBand(float(np.mean(ys)), tuple(group)))
        label_lanes.append(LabelLane(name, float(x0), float(x1), tuple(bands)))

    if settings.blur_sigma > 0:
        img = cv2.GaussianBlur(img, (0, 0), settings.blur_sigma)
    img = img + rng.normal(0.0, settings.noise_sd, img.shape).astype(np.float32)
    img = np.clip(img, 0.0, 1.0)
    if settings.invert:
        img = 1.0 - img
    if settings.rotation_deg:
        m = cv2.getRotationMatrix2D((width / 2.0, HEIGHT / 2.0), float(settings.rotation_deg), 1.0)
        img = cv2.warpAffine(img, m, (width, HEIGHT), flags=cv2.INTER_LINEAR, borderMode=cv2.BORDER_REPLICATE)

        def move(x: float, y: float) -> tuple[float, float]:
            px, py = m @ np.array([x, y, 1.0])
            return float(px), float(py)

        label_lanes = [_move_lane(lane, move) for lane in label_lanes]

    name = f"sentetik_seed{settings.seed}.png"
    label = GelLabel(
        image=name, source=SYNTHETIC_SOURCE, label=LABEL_SYNTHETIC, lanes=tuple(label_lanes),
        dna=dna or "sentetik (rastgele parçalar)", enzymes=tuple(enzymes), ladder=ladder.name,
        ladder_lane=ladder.name, labeled_by="otomatik (synthetic.py)", expert_checked=False, notes=tuple(notes),
    )
    return SyntheticGel(encode_png(img), img, label, name)


def _move_lane(lane: LabelLane, move) -> LabelLane:
    mid = float(np.mean([b.y for b in lane.bands])) if lane.bands else HEIGHT / 2.0
    cx, _ = move(lane.center, mid)
    half = (lane.x1 - lane.x0) / 2.0
    return LabelLane(lane.name, cx - half, cx + half, tuple(LabelBand(move(lane.center, b.y)[1], b.bp) for b in lane.bands))
