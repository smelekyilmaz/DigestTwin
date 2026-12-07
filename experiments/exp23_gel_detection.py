"""Deney 2 ve 3 — Band detection and ladder calibration (SYNTHETIC for now).

Difficulty grid: noise level × blur level × seed. Synthetic gels come from the
Stage 3 model with the TEST LADDER (fake values); results are a robustness
test of the software, not real-gel performance. Lane count is detected
automatically (not given). Images in data/gels/ labelled "gerçek" are
processed into a separate table; without them the report says "gerçek veri
bekleniyor".

    python -m experiments.exp23_gel_detection --seed 0
"""

from __future__ import annotations

import sys
from pathlib import Path

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from digesttwin.exceptions import DigestTwinError  # noqa: E402
from digesttwin.gel.ladders import load_ladders  # noqa: E402
from digesttwin.image.labels import LABEL_REAL, parse_label  # noqa: E402
from digesttwin.image.settings import load_image_config  # noqa: E402
from digesttwin.image.synthetic import SyntheticSettings, generate, load_test_ladder  # noqa: E402
from experiments.common import LABEL_REAL as REAL, LABEL_SYNTHETIC, ROOT, WAITING, out_dir, parser, save_fig, style, write_csv, write_params  # noqa: E402
from experiments.gel_common import measure  # noqa: E402

NAME = "exp23"
NOISE = (0.01, 0.03, 0.05, 0.08, 0.12)
BLUR = (0.8, 1.2, 1.6, 2.0, 2.5)
SEEDS = 5
GRADIENT = 0.10


def _prf(tp: int, fp: int, fn: int) -> tuple[float, float, float]:
    p = tp / (tp + fp) if tp + fp else float("nan")
    r = tp / (tp + fn) if tp + fn else float("nan")
    f = 2 * p * r / (p + r) if p + r else float("nan")
    return p, r, f


def row_for(m, **extra) -> dict:
    p, r, f = _prf(m.tp, m.fp, m.fn)
    errs = np.abs(m.bp_errors_pct)
    return {**extra, "TP": m.tp, "FP": m.fp, "FN": m.fn, "precision": p, "recall": r, "F1": f,
            "serit_bulunan": m.lanes_found, "serit_beklenen": m.lanes_expected, "serit_dogru": m.lanes_found == m.lanes_expected,
            "kalibre": m.calibrated, "kalibrasyon_notu": m.calibration_note, "R2": m.r2, "LOO_ort_yuzde": m.loo_mean_pct,
            "bp_hata_ort_yuzde": float(errs.mean()) if len(errs) else None,
            "bp_hata_medyan_yuzde": float(np.median(errs)) if len(errs) else None,
            "eslesen_ornek_bant": len(m.bp_errors_pct), "kalibrasyon_disi": m.out_of_range}


def summarise(grid: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for (noise, blur), g in grid.groupby(["gurultu_ss", "bulaniklik_sigma"]):
        p, r, f = _prf(int(g["TP"].sum()), int(g["FP"].sum()), int(g["FN"].sum()))
        rows.append({"gurultu_ss": noise, "bulaniklik_sigma": blur, "n_goruntu": len(g), "precision": p, "recall": r, "F1": f,
                     "TP": int(g["TP"].sum()), "FP": int(g["FP"].sum()), "FN": int(g["FN"].sum()),
                     "serit_dogru_orani": g["serit_dogru"].mean(), "kalibrasyon_basari_orani": g["kalibre"].mean(),
                     "R2_ort": g["R2"].mean(), "LOO_ort_yuzde": g["LOO_ort_yuzde"].mean(),
                     "bp_hata_ort_yuzde": g["bp_hata_ort_yuzde"].mean(), "bp_hata_medyan_yuzde": g["bp_hata_medyan_yuzde"].median()})
    return pd.DataFrame(rows)


def heatmap(summary: pd.DataFrame, column: str, title: str, path: Path, label: str, fmt: str = "{:.2f}") -> None:
    table = summary.pivot(index="gurultu_ss", columns="bulaniklik_sigma", values=column)
    fig, ax = plt.subplots(figsize=(4.2, 3.2))
    im = ax.imshow(table.to_numpy(dtype=float), cmap="viridis", aspect="auto", origin="lower")
    ax.set_xticks(range(len(table.columns)), [f"{c:g}" for c in table.columns])
    ax.set_yticks(range(len(table.index)), [f"{i:g}" for i in table.index])
    ax.set_xlabel("bulanıklık (Gauss σ, px)")
    ax.set_ylabel("gürültü (SS)")
    ax.grid(False)
    for (i, j), v in np.ndenumerate(table.to_numpy(dtype=float)):
        if np.isfinite(v):
            ax.text(j, i, fmt.format(v), ha="center", va="center", fontsize=6, color="w")
    fig.colorbar(im, ax=ax)
    ax.set_title(title)
    fig.tight_layout()
    save_fig(fig, path, label)


def real_images() -> list[tuple[Path, Path]]:
    """(image, label) pairs in data/gels/ whose label says 'gerçek'."""
    out = []
    for label_path in sorted((ROOT / "data" / "gels").glob("*.y*ml")):
        try:
            label = parse_label(label_path.read_text(encoding="utf-8"))
        except DigestTwinError:
            continue
        image = label_path.parent / label.image
        if label.label == LABEL_REAL and image.is_file():
            out.append((image, label_path))
    return out


def process_real(folder: Path, cfg) -> str:
    pairs = real_images()
    if not pairs:
        msg = ("gerçek veri bekleniyor: data/gels/ içinde 'etiket: gerçek' olan, merdiveni bilinen görüntü + etiket "
               "dosyası yok (kalibrasyon için bp gerekir).\n\nMerdivensiz gerçek veri (yalnız şerit/bant tespiti): "
               "GelGenie sonuçları `results/exp2_gelgenie/` (python -m experiments.exp2_gelgenie). Etiket notu: "
               "Şerit etiketleri maskeden türetildi (yaklaşık); birbirine değen bantlar tek lekede birleşmiş olabilir.")
        (folder / "real_DURUM.md").write_text(f"# Deney 2/3 — gerçek veri\n\n**Durum: {WAITING}.**\n\n{msg}\n", encoding="utf-8")
        return msg
    ladders = load_ladders()
    rows = []
    for image, label_path in pairs:
        label = parse_label(label_path.read_text(encoding="utf-8"))
        ladder = ladders.get(label.ladder)
        m = measure(image.read_bytes(), image.name, label, ladder, cfg)
        rows.append(row_for(m, goruntu=image.name, merdiven=label.ladder if ladder else "yok (config/ladders.yaml'da değil)",
                            uzman_kontrolu=label.expert_checked, etiketleyen=label.labeled_by))
    write_csv(pd.DataFrame(rows), folder / "real.csv", REAL)
    return f"{len(rows)} gerçek görüntü işlendi (real.csv)."


def main(argv: list[str] | None = None) -> int:
    args = parser(__doc__.splitlines()[0]).parse_args(argv)
    folder = out_dir(args, NAME)
    style()
    cfg = load_image_config()
    ladder = load_test_ladder()
    noise, blur, seeds = ((0.01, 0.08), (0.8, 2.0), 1) if args.quick else (NOISE, BLUR, SEEDS)
    rows = []
    for n in noise:
        for b in blur:
            for s in range(seeds):
                seed = args.seed * 1000 + s
                gel = generate(SyntheticSettings(seed=seed, noise_sd=n, blur_sigma=b, gradient=GRADIENT))
                m = measure(gel.png, gel.name, gel.label, ladder, cfg)
                rows.append(row_for(m, gurultu_ss=n, bulaniklik_sigma=b, seed=seed))
    grid = pd.DataFrame(rows)
    summary = summarise(grid)
    write_csv(grid, folder / "grid.csv", LABEL_SYNTHETIC)
    write_csv(summary, folder / "summary.csv", LABEL_SYNTHETIC)
    heatmap(summary, "F1", "Deney 2: bant tespiti F1 (sentetik)", folder / "fig_f1_heatmap.png", LABEL_SYNTHETIC)
    heatmap(summary, "bp_hata_medyan_yuzde", "Deney 3: medyan |% bp hatası| (sentetik, test merdiveni)",
            folder / "fig_bp_error_heatmap.png", LABEL_SYNTHETIC, "{:.2f}")
    fig, axes = plt.subplots(1, 2, figsize=(7, 2.8))
    for b, g in summary.groupby("bulaniklik_sigma"):
        axes[0].plot(g["gurultu_ss"], g["F1"], marker="o", label=f"σ={b:g}")
        axes[1].plot(g["gurultu_ss"], g["bp_hata_medyan_yuzde"], marker="o", label=f"σ={b:g}")
    axes[0].set(xlabel="gürültü (SS)", ylabel="F1", title="Bant tespiti gürbüzlüğü")
    axes[1].set(xlabel="gürültü (SS)", ylabel="medyan |% bp hatası|", title="Kalibrasyon gürbüzlüğü")
    axes[0].legend()
    fig.tight_layout()
    save_fig(fig, folder / "fig_robustness.png", LABEL_SYNTHETIC)
    real_note = process_real(folder, cfg)
    write_params(folder, "Deney 2 ve 3 — bant tespiti ve kalibrasyon", {
        "seed": args.seed, "quick": args.quick, "gurultu_duzeyleri": list(noise), "bulaniklik_duzeyleri": list(blur),
        "seed_sayisi": seeds, "egim": GRADIENT, "merdiven": ladder.name, "tolerans_px": cfg.tolerance_px,
        "serit_sayisi": "otomatik (verilmedi)", "kalibrasyon": "doğrusal, otomatik eşleme"},
        LABEL_SYNTHETIC, notes=["SENTETİK görüntüler (Aşama 3 modeli) ve TEST MERDİVENİ — gerçek değil: yazılım gürbüzlük testi, "
                                "gerçek jel başarısı değil.", real_note])
    print(f"[{NAME}] bitti: {folder} ({len(grid)} görüntü). {real_note}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
