"""Ablation (SYNTHETIC, controlled corruptions).

A) Fuzzy score vs simple threshold score. Expected bands: seeded random
   fragments (well separated, no co-migration). Observed bands = expected ×
   (1 + 1 % noise), then ONE corruption type at increasing levels:
   missing bands (0–4), extra bands (0–4), systematic % bp shift (0–20 %).
   Matching and scores are the Module 05 functions (no image). Reported:
   Spearman correlation of each score with the corruption level, and
   discriminability = share of consecutive levels whose mean scores differ by
   at least 1 point, plus the score range over the levels.

B) Calibrated vs uncalibrated bp estimate. Synthetic gels (test ladder) are
   compressed vertically by a run-length factor f (shorter run → bands
   closer to the wells) to mimic different run times. Calibrated: ladder fit
   (Module 04). Uncalibrated: Stage 3 scale model without a ladder —
   d = y / image height mapped with the visible range of fitness.yaml.

    python -m experiments.ablation --seed 0
"""

from __future__ import annotations

import math
import random
import sys
from dataclasses import replace
from pathlib import Path

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import cv2  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.stats import spearmanr  # noqa: E402

from digesttwin.compare.fuzzy import fuzzy_score, inputs_from, load_fuzzy_config, simple_threshold_score  # noqa: E402
from digesttwin.compare.matching import ExpectedBand, ObservedBand, match_bands  # noqa: E402
from digesttwin.gel.virtual_gel import GelConfig, GelScale, load_gel_settings  # noqa: E402
from digesttwin.image.labels import LabelBand, LabelLane  # noqa: E402
from digesttwin.image.loader import encode_png  # noqa: E402
from digesttwin.image.settings import load_image_config  # noqa: E402
from digesttwin.image.synthetic import GEL_TOP, SyntheticSettings, generate, load_test_ladder  # noqa: E402
from digesttwin.optimize.fitness import load_fitness_config  # noqa: E402
from experiments.common import LABEL_SYNTHETIC, out_dir, parser, save_fig, style, write_csv, write_params  # noqa: E402
from experiments.gel_common import measure  # noqa: E402

NAME = "ablation"
LEVELS = {"eksik_bant": [0, 1, 2, 3, 4], "fazla_bant": [0, 1, 2, 3, 4], "kayma_yuzde": [0, 2, 4, 6, 8, 10, 12, 15, 20]}
N_FRAGMENTS = 6
RUN_FACTORS = (0.8, 0.9, 1.0)


def _fragments(rng: random.Random, n: int = N_FRAGMENTS, gap: float = 0.08) -> list[int]:
    while True:
        logs = sorted(rng.uniform(math.log10(150), math.log10(8000)) for _ in range(n))
        if all(b - a >= gap for a, b in zip(logs, logs[1:])):
            return [int(round(10 ** v)) for v in logs]


def scenario(kind: str, level: float, seed: int, cfg) -> dict:
    rng = random.Random(seed)
    frags = _fragments(rng)
    expected = [ExpectedBand(float(f), (f,)) for f in frags]
    observed = [f * (1 + rng.gauss(0, 0.01)) for f in frags]
    if kind == "eksik_bant":
        for i in sorted(rng.sample(range(len(observed)), int(level)), reverse=True):
            observed.pop(i)
    elif kind == "fazla_bant":
        added = 0
        while added < int(level):
            v = 10 ** rng.uniform(math.log10(120), math.log10(9500))
            if all(abs(math.log10(v) - math.log10(f)) >= 0.06 for f in frags + observed[len(frags):]):
                observed.append(v)
                added += 1
    else:
        observed = [o * (1 + level / 100) for o in observed]
    obs = [ObservedBand(bp, float(i), i + 1) for i, bp in enumerate(sorted(observed, reverse=True))]
    match = match_bands(expected, obs, cfg.tolerance_pct)
    inputs = inputs_from(match.match_ratio, match.mean_abs_error_pct, len(match.extra), cfg)
    fz = fuzzy_score(inputs, cfg)
    return {"bozulma": kind, "duzey": level, "seed": seed, "eslesme_orani": inputs.match_ratio, "hata_yuzde": inputs.error_pct,
            "fazla": inputs.extra_bands, "bulanik_puan": fz.score, "bulanik_ham": fz.raw_score,
            "basit_esik_puan": simple_threshold_score(inputs, cfg)}


def discriminability(means: list[float], min_diff: float = 1.0) -> float:
    diffs = [abs(b - a) for a, b in zip(means, means[1:])]
    return sum(d >= min_diff for d in diffs) / len(diffs) if diffs else float("nan")


def part_a(seeds: list[int], folder: Path, levels: dict) -> pd.DataFrame:
    cfg = load_fuzzy_config()
    rows = [scenario(kind, level, seed, cfg) for kind, lv in levels.items() for level in lv for seed in seeds]
    df = pd.DataFrame(rows)
    write_csv(df, folder / "fuzzy_vs_threshold_runs.csv", LABEL_SYNTHETIC)
    stats = []
    for kind, g in df.groupby("bozulma", sort=False):
        for col, method in (("bulanik_puan", "Bulanık mantık"), ("basit_esik_puan", "Basit eşik")):
            constant = g[col].nunique() <= 1
            rho, p = (float("nan"), float("nan")) if constant else spearmanr(g["duzey"], g[col])
            means = g.groupby("duzey")[col].mean().tolist()
            stats.append({"bozulma": kind, "yontem": method, "spearman_rho": float(rho), "p": float(p),
                          "ayirt_edilebilir_ardisik_duzey_orani": discriminability(means),
                          "puan_araligi": float(max(means) - min(means)), "duzey_ortalamalari": "; ".join(f"{m:.1f}" for m in means),
                          "not": "puan sabit: Spearman tanımsız" if constant else ""})
    stats_df = pd.DataFrame(stats)
    write_csv(stats_df, folder / "fuzzy_vs_threshold_stats.csv", LABEL_SYNTHETIC)
    fig, axes = plt.subplots(1, len(levels), figsize=(3.2 * len(levels), 2.8))
    for ax, (kind, g) in zip(np.atleast_1d(axes), df.groupby("bozulma", sort=False)):
        for col, method in (("bulanik_puan", "Bulanık mantık"), ("basit_esik_puan", "Basit eşik")):
            s = g.groupby("duzey")[col].agg(["mean", "std"])
            ax.errorbar(s.index, s["mean"], yerr=s["std"], marker="o", capsize=2, label=method)
        ax.set(xlabel=kind.replace("_", " "), ylabel="puan (0–100)", ylim=(-5, 105), title=kind.replace("_", " "))
        ax.legend()
    fig.suptitle("Ablasyon: bulanık mantık ve basit eşik (sentetik bozulmalar)")
    fig.tight_layout()
    save_fig(fig, folder / "fig_fuzzy_vs_threshold.png", LABEL_SYNTHETIC)
    return stats_df


def _compress(gel, f: float):
    """Vertical run-length change: y' = GEL_TOP + (y − GEL_TOP)·f (image and label)."""
    h, w = gel.image.shape
    m = np.float32([[1, 0, 0], [0, f, GEL_TOP * (1 - f)]])
    img = cv2.warpAffine(gel.image, m, (w, h), flags=cv2.INTER_LINEAR, borderMode=cv2.BORDER_REPLICATE)
    lanes = tuple(LabelLane(lane.name, lane.x0, lane.x1, tuple(LabelBand(GEL_TOP + (b.y - GEL_TOP) * f, b.bp) for b in lane.bands))
                  for lane in gel.label.lanes)
    return encode_png(img), replace(gel.label, lanes=lanes)


def part_b(seeds: list[int], folder: Path, factors) -> pd.DataFrame:
    cfg = load_image_config()
    ladder = load_test_ladder()
    gel_cfg, _ = load_gel_settings()
    fit = load_fitness_config()
    scale = GelScale.from_range(fit.max_bp, fit.min_bp, GelConfig(gel_cfg.d_top, gel_cfg.d_bottom, gel_cfg.comigration_log10_threshold),
                                "fitness.yaml görünür aralık (merdivensiz)")
    rows = []
    for f in factors:
        for seed in seeds:
            gel = generate(SyntheticSettings(seed=seed, noise_sd=0.03, blur_sigma=1.2, gradient=0.10))
            png, label = _compress(gel, f)
            m = measure(png, gel.name, label, ladder, cfg)
            height = m.analysis.processed.image.shape[0]
            for truth, y in m.pairs:
                cal_bp = m.analysis.calibration.predict(y)[0] if m.analysis.calibration else None
                d = y / height
                uncal = 10 ** ((scale.a - d) / scale.b)
                rows.append({"kosu_faktoru": f, "seed": seed, "gercek_bp": truth, "y_px": y,
                             "kalibrasyonlu_bp": cal_bp, "kalibrasyonlu_hata_yuzde": None if cal_bp is None else (cal_bp - truth) / truth * 100,
                             "kalibrasyonsuz_bp": uncal, "kalibrasyonsuz_hata_yuzde": (uncal - truth) / truth * 100})
    df = pd.DataFrame(rows)
    write_csv(df, folder / "calibration_ablation_runs.csv", LABEL_SYNTHETIC)
    summary = []
    for f, g in df.groupby("kosu_faktoru"):
        cal = g["kalibrasyonlu_hata_yuzde"].dropna().abs()
        unc = g["kalibrasyonsuz_hata_yuzde"].abs()
        summary.append({"kosu_faktoru": f, "n_bant": len(g), "kalibrasyonlu_n": len(cal),
                        "kalibrasyonlu_ort": cal.mean(), "kalibrasyonlu_medyan": cal.median(),
                        "kalibrasyonsuz_ort": unc.mean(), "kalibrasyonsuz_medyan": unc.median()})
    s = pd.DataFrame(summary)
    write_csv(s, folder / "calibration_ablation_summary.csv", LABEL_SYNTHETIC)
    fig, ax = plt.subplots(figsize=(4.5, 3))
    x = np.arange(len(s))
    ax.bar(x - 0.2, s["kalibrasyonlu_medyan"], 0.4, label="kalibrasyonlu (merdiven)")
    ax.bar(x + 0.2, s["kalibrasyonsuz_medyan"], 0.4, label="kalibrasyonsuz (Aşama 3 ölçeği)")
    ax.set_xticks(x, [f"f = {v:g}" for v in s["kosu_faktoru"]])
    ax.set_yscale("symlog", linthresh=0.1)
    ax.set_ylabel("medyan |% bp hatası|")
    ax.set_title("Ablasyon: kalibrasyon (sentetik, koşu uzunluğu faktörü)")
    ax.legend()
    fig.tight_layout()
    save_fig(fig, folder / "fig_calibration_ablation.png", LABEL_SYNTHETIC)
    return s


def main(argv: list[str] | None = None) -> int:
    args = parser(__doc__.splitlines()[0]).parse_args(argv)
    folder = out_dir(args, NAME)
    style()
    if args.quick:
        seeds_a, seeds_b, levels, factors = [args.seed], [args.seed], {k: v[:3] for k, v in LEVELS.items()}, (0.9, 1.0)
    else:
        seeds_a, seeds_b, levels, factors = [args.seed * 1000 + i for i in range(20)], [args.seed * 1000 + i for i in range(10)], LEVELS, RUN_FACTORS
    stats = part_a(seeds_a, folder, levels)
    cal = part_b(seeds_b, folder, factors)
    write_params(folder, "Ablasyon", {
        "seed": args.seed, "quick": args.quick, "A_seedler": seeds_a, "A_duzeyler": levels, "A_parca_sayisi": N_FRAGMENTS,
        "A_temel_gurultu": "gözlenen = beklenen × (1 + N(0, %1))", "B_seedler": seeds_b, "B_kosu_faktorleri": list(factors),
        "B_kalibrasyonsuz_model": "d = y / görüntü yüksekliği; fitness.yaml görünür aralığı d_top/d_bottom'a eşlenir (Aşama 3)",
        "fuzzy_yaml": "config/fuzzy.yaml (model tercihi)"},
        LABEL_SYNTHETIC, notes=["Sentetik, kontrollü bozulmalar; makale bulgusu değil, yöntem karşılaştırması.",
                                "B bölümünde sentetik geometri sabit olduğu için f = 1,0 kalibrasyonsuz model için en uygun durumdur; "
                                "gerçek jelde koşu süresi ve agaroz değişir."])
    print(f"[{NAME}] bitti: {folder}")
    print(stats.to_string(index=False))
    print(cal.to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
