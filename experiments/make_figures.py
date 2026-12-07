"""Paper tables (Markdown + CSV) and figures (one style, 300 dpi) from the CSV files under results/.

Missing inputs are reported, never invented. Every table keeps its data label column.

    python -m experiments.make_figures
"""

from __future__ import annotations

import sys
from pathlib import Path

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from experiments.common import RESULTS, out_dir, parser, save_fig, style, write_params  # noqa: E402

NAME = "paper"


def md_table(df: pd.DataFrame, digits: int = 3) -> str:
    def cell(v: object) -> str:
        if isinstance(v, float):
            return "—" if np.isnan(v) else f"{v:.{digits}g}" if abs(v) < 1e-3 and v != 0 else f"{v:.{digits}f}".rstrip("0").rstrip(".")
        return str(v).replace("|", "\\|")
    lines = ["| " + " | ".join(map(str, df.columns)) + " |", "|" + "---|" * len(df.columns)]
    lines += ["| " + " | ".join(cell(v) for v in row) + " |" for row in df.itertuples(index=False)]
    return "\n".join(lines)


def _read(path: Path) -> pd.DataFrame | None:
    return pd.read_csv(path, encoding="utf-8-sig") if path.is_file() else None


def table(df: pd.DataFrame, name: str, title: str, folder: Path, made: list[str]) -> None:
    df.to_csv(folder / f"{name}.csv", index=False, encoding="utf-8-sig")
    (folder / f"{name}.md").write_text(f"### {title}\n\n{md_table(df)}\n", encoding="utf-8")
    made.append(f"{name}.md/.csv")


def main(argv: list[str] | None = None) -> int:
    ap = parser(__doc__.splitlines()[0])
    ap.add_argument("--results", type=Path, default=RESULTS)
    args = ap.parse_args(argv)
    folder = out_dir(args, NAME)
    style()
    res = args.results
    made, missing = [], []

    s4, w4, c4 = _read(res / "exp4" / "summary.csv"), _read(res / "exp4" / "wilcoxon.csv"), _read(res / "exp4" / "convergence.csv")
    if s4 is not None:
        cols = ["veri_etiketi", "ga_ayari", "senaryo", "uzay", "yontem", "n_kosu", "en_iyi_ort", "en_iyi_ss", "fark_ort",
                "optimum_bulma_orani", "benzersiz_degerlendirme_ort", "uzayin_yuzdesi", "sure_s_ort"]
        table(s4[cols], "tablo_deney4_ozet", "Deney 4: GA ölçeklenmesi", folder, made)
    else:
        missing.append("exp4/summary.csv")
    if w4 is not None:
        table(w4, "tablo_deney4_wilcoxon", "Deney 4: GA – rastgele arama (Wilcoxon işaretli sıra)", folder, made)
    if c4 is not None:
        fig, ax = plt.subplots(figsize=(4.5, 3))
        for (setting, n, k), g in c4.groupby(["ga_ayari", "katalog", "k"], sort=False):
            ratio = (g["en_iyi"] / g["optimum"]).groupby(g["nesil"]).mean()
            ax.plot(ratio.index, ratio.values, label=f"{n}/≤{k} ({setting})")
        ax.axhline(1, color="k", linestyle="--", linewidth=0.8)
        ax.set(xlabel="nesil", ylabel="en iyi fitness / optimum (ortalama)", title="Şekil: GA yakınsaması")
        ax.legend()
        save_fig(fig, folder / "sekil_deney4_yakinsama.png", str(c4["veri_etiketi"].iloc[0]))
        made.append("sekil_deney4_yakinsama.png")

    s23 = _read(res / "exp23" / "summary.csv")
    if s23 is not None:
        table(s23[["veri_etiketi", "gurultu_ss", "bulaniklik_sigma", "n_goruntu", "precision", "recall", "F1", "serit_dogru_orani",
                   "R2_ort", "LOO_ort_yuzde", "bp_hata_medyan_yuzde"]], "tablo_deney23", "Deney 2–3: bant tespiti ve kalibrasyon",
              folder, made)
        fig, axes = plt.subplots(1, 2, figsize=(7, 2.8))
        for b, g in s23.groupby("bulaniklik_sigma"):
            axes[0].plot(g["gurultu_ss"], g["F1"], marker="o", label=f"σ={b:g}")
            axes[1].plot(g["gurultu_ss"], g["bp_hata_medyan_yuzde"], marker="o", label=f"σ={b:g}")
        axes[0].set(xlabel="gürültü (SS)", ylabel="F1", title="Bant tespiti")
        axes[1].set(xlabel="gürültü (SS)", ylabel="medyan |% bp hatası|", title="Kalibrasyon")
        axes[0].legend()
        fig.tight_layout()
        save_fig(fig, folder / "sekil_deney23_gurbuzluk.png", str(s23["veri_etiketi"].iloc[0]))
        made.append("sekil_deney23_gurbuzluk.png")
    else:
        missing.append("exp23/summary.csv")

    fa, ca = _read(res / "ablation" / "fuzzy_vs_threshold_stats.csv"), _read(res / "ablation" / "calibration_ablation_summary.csv")
    if fa is not None:
        table(fa, "tablo_ablasyon_bulanik", "Ablasyon: bulanık mantık ve basit eşik", folder, made)
        fig, ax = plt.subplots(figsize=(4.5, 3))
        kinds = list(dict.fromkeys(fa["bozulma"]))
        x = np.arange(len(kinds))
        for i, method in enumerate(dict.fromkeys(fa["yontem"])):
            vals = [fa[(fa["bozulma"] == k) & (fa["yontem"] == method)]["ayirt_edilebilir_ardisik_duzey_orani"].iloc[0] for k in kinds]
            ax.bar(x + (i - 0.5) * 0.38, vals, 0.38, label=method)
        ax.set_xticks(x, [k.replace("_", " ") for k in kinds])
        ax.set(ylabel="ayırt edilebilir ardışık düzey oranı", ylim=(0, 1.05), title="Şekil: ayırt edicilik")
        ax.legend()
        save_fig(fig, folder / "sekil_ablasyon_ayirt_edicilik.png", str(fa["veri_etiketi"].iloc[0]))
        made.append("sekil_ablasyon_ayirt_edicilik.png")
    else:
        missing.append("ablation/fuzzy_vs_threshold_stats.csv")
    if ca is not None:
        table(ca, "tablo_ablasyon_kalibrasyon", "Ablasyon: kalibrasyonlu ve kalibrasyonsuz bp tahmini", folder, made)
    e1, e5 = _read(res / "exp1" / "comparison.csv"), _read(res / "exp5" / "cases.csv")
    if e1 is not None:
        table(e1, "tablo_deney1", "Deney 1: NEBcutter karşılaştırması", folder, made)
    else:
        missing.append("exp1/comparison.csv (veri bekleniyor)")
    if e5 is not None:
        table(e5, "tablo_deney5", "Deney 5: uçtan uca", folder, made)
    write_params(folder, "Makale tabloları ve şekilleri", {"girdi": str(res), "uretilen": made, "eksik": missing}, "karışık (her tabloda veri_etiketi)",
                 notes=["Eksik girdiler uydurulmaz; ilgili tablo/şekil üretilmez."])
    print(f"[{NAME}] üretilen: {len(made)}; eksik: {', '.join(missing) or 'yok'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
