"""Deney 4 — GA scaling: exhaustive search (true optimum) vs GA vs random search with the same budget.

Scenarios: 10 enzymes / k ≤ 3, 25 / ≤ 3, 40 / ≤ 5 (experiment catalogues from
experiments/catalogs, NOT the project catalogue). DNA: seeded synthetic random
sequences (data label "sentetik"); reference FASTA files registered in
data/sequences/sequences.yaml are added with label "referans" when present.
For every (DNA, scenario): one exhaustive search, then for each GA seed a GA
run and a random search whose budget equals that GA run's unique evaluations.
Extra: 40/≤5 sensitivity with a larger GA budget (population 50, 40 generations).

    python -m experiments.exp4_ga_scaling --seed 0
"""

from __future__ import annotations

import json
import random
import sys
import time
from dataclasses import replace
from datetime import date
from pathlib import Path

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.stats import rankdata, wilcoxon  # noqa: E402

from digesttwin.optimize.baselines import exhaustive_search, random_search, space_size  # noqa: E402
from digesttwin.optimize.fitness import CutIndex, Evaluator, load_fitness_config  # noqa: E402
from digesttwin.optimize.ga import GAConfig, load_ga_config, run_ga  # noqa: E402
from digesttwin.sequence_io import load_registered, load_sequence_registry  # noqa: E402
from experiments import catalogs  # noqa: E402
from experiments.common import (  # noqa: E402
    LABEL_REFERENCE,
    LABEL_SYNTHETIC,
    ROOT,
    out_dir,
    parser,
    save_fig,
    style,
    write_csv,
    write_params,
)

NAME = "exp4"
SCENARIOS = ((10, 3), (25, 3), (40, 5))
LENGTHS = (5000, 10000, 48000)
DNA_SEEDS = 3
GA_SEEDS = 10
BIG_GA = {"population": 50, "generations": 40}
EPS = 1e-12


def synthetic_dna(length: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(length))


def dna_set(lengths, n_seeds: int, base_seed: int) -> list[dict]:
    items = [{"dna": f"sentetik_{length // 1000}kb_s{s}", "length": length, "seq": synthetic_dna(length, base_seed * 1000 + length + s),
              "label": LABEL_SYNTHETIC} for length in lengths for s in range(n_seeds)]
    for entry in load_sequence_registry(ROOT / "data" / "sequences" / "sequences.yaml"):
        record = load_registered(entry)
        items.append({"dna": record.name, "length": len(record.sequence), "seq": record.sequence, "label": LABEL_REFERENCE})
    return items


def run_scenario(dna: dict, catalog: list[str], k: int, seeds: list[int], ga_cfg: GAConfig, fit_cfg, method_tag: str = "") -> tuple[list[dict], list[dict]]:
    cfg = replace(fit_cfg, max_enzymes=k)
    index = CutIndex(dna["seq"], False, catalog)
    exh = exhaustive_search(Evaluator(index, cfg), k, limit=None, top=1)
    optimum = exh.best.total
    base = {"dna": dna["dna"], "dna_uzunluk": dna["length"], "veri_etiketi": dna["label"], "katalog": len(catalog), "k": k,
            "uzay": space_size(len(catalog), k), "optimum": optimum, "ga_ayari": method_tag or "varsayilan"}
    rows = [{**base, "yontem": "Tam arama", "seed": None, "en_iyi": optimum, "fark": 0.0, "optimum_bulundu": True,
             "benzersiz_degerlendirme": exh.unique_evaluations, "sure_s": exh.seconds, "kombinasyon": "+".join(exh.best.combo)}]
    history = []
    for seed in seeds:
        t0 = time.perf_counter()
        ga = run_ga(Evaluator(index, cfg), k, seed, ga_cfg)
        ga_s = time.perf_counter() - t0
        rnd = random_search(Evaluator(index, cfg), k, ga.unique_evaluations, seed)
        for method, res, secs, unique in (("GA", ga.best, ga_s, ga.unique_evaluations),
                                          ("Rastgele arama", rnd.best, rnd.seconds, rnd.unique_evaluations)):
            rows.append({**base, "yontem": method, "seed": seed, "en_iyi": res.total, "fark": optimum - res.total,
                         "optimum_bulundu": res.total >= optimum - EPS, "benzersiz_degerlendirme": unique, "sure_s": secs,
                         "kombinasyon": "+".join(res.combo)})
        history += [{**base, "seed": seed, "nesil": h["gen"], "en_iyi": h["best"], "ortalama": h["mean"]} for h in ga.history]
    return rows, history


def summarise(runs: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for (setting, n, k, method), g in runs.groupby(["ga_ayari", "katalog", "k", "yontem"], sort=False):
        rows.append({"ga_ayari": setting, "senaryo": f"{n}/≤{k}", "katalog": n, "k": k, "uzay": int(g["uzay"].iloc[0]),
                     "yontem": method, "n_kosu": len(g), "en_iyi_ort": g["en_iyi"].mean(), "en_iyi_ss": g["en_iyi"].std(ddof=1),
                     "fark_ort": g["fark"].mean(), "fark_ss": g["fark"].std(ddof=1),
                     "optimum_bulma_orani": g["optimum_bulundu"].mean(),
                     "benzersiz_degerlendirme_ort": g["benzersiz_degerlendirme"].mean(),
                     "uzayin_yuzdesi": 100 * g["benzersiz_degerlendirme"].mean() / g["uzay"].iloc[0],
                     "sure_s_ort": g["sure_s"].mean()})
    return pd.DataFrame(rows)


def rank_biserial(diff: np.ndarray) -> float | None:
    """Matched-pairs rank-biserial correlation over the non-zero differences: (R+ − R−) / (R+ + R−), in [−1, 1].

    +1: GA better in every non-tied pair; 0: no tendency. Ties are dropped, as in the Wilcoxon test.
    """
    d = diff[np.abs(diff) > EPS]
    if d.size == 0:
        return None
    ranks = rankdata(np.abs(d))
    return float((ranks[d > 0].sum() - ranks[d < 0].sum()) / ranks.sum())


def wilcoxon_table(runs: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for (setting, n, k), g in runs.groupby(["ga_ayari", "katalog", "k"], sort=False):
        ga = g[g["yontem"] == "GA"].set_index(["dna", "seed"])["en_iyi"]
        rnd = g[g["yontem"] == "Rastgele arama"].set_index(["dna", "seed"])["en_iyi"]
        diff = (ga - rnd.reindex(ga.index)).dropna()
        wins, losses, ties = int((diff > EPS).sum()), int((diff < -EPS).sum()), int((diff.abs() <= EPS).sum())
        if wins + losses == 0:
            stat, p, note = None, None, "bütün çiftler eşit; test uygulanamaz"
        else:
            res = wilcoxon(diff.to_numpy(), zero_method="wilcox", alternative="two-sided")
            stat, p, note = float(res.statistic), float(res.pvalue), "eşit çiftler testten çıkarıldı (wilcox)"
        direction = "GA > rastgele" if diff.median() > EPS or (wins > losses and diff.mean() > 0) else (
            "GA < rastgele" if diff.median() < -EPS or (losses > wins and diff.mean() < 0) else "fark yok")
        rows.append({"ga_ayari": setting, "senaryo": f"{n}/≤{k}", "eslestirme": "aynı DNA × aynı seed (GA ve rastgele aynı bütçe)",
                     "n_dna": int(diff.index.get_level_values(0).nunique()), "n_seed": int(diff.index.get_level_values(1).nunique()),
                     "n_cift": len(diff), "n_test": wins + losses, "GA_iyi": wins, "rastgele_iyi": losses,
                     "esit": ties, "fark_medyan": float(diff.median()), "fark_ort": float(diff.mean()),
                     "wilcoxon_W": stat, "p": p, "etki_r_rb": rank_biserial(diff.to_numpy()), "etki_yonu": direction, "not": note})
    return pd.DataFrame(rows)


def plot_convergence(history: pd.DataFrame, folder: Path, label: str) -> None:
    settings = history[["ga_ayari", "katalog", "k"]].drop_duplicates().itertuples(index=False)
    settings = list(settings)
    fig, axes = plt.subplots(1, len(settings), figsize=(3.2 * len(settings), 2.8), squeeze=False)
    for ax, (setting, n, k) in zip(axes[0], settings):
        g = history[(history["ga_ayari"] == setting) & (history["katalog"] == n) & (history["k"] == k)].copy()
        g["oran"] = g["en_iyi"] / g["optimum"].where(g["optimum"] > 0, np.nan)
        stats = g.groupby("nesil")["oran"].agg(["mean", "std", "min", "max"])
        ax.plot(stats.index, stats["mean"], color="#1f77b4", label="ortalama")
        ax.fill_between(stats.index, stats["min"], stats["max"], alpha=0.2, color="#1f77b4", label="en düşük–en yüksek")
        ax.axhline(1.0, color="#d62728", linestyle="--", linewidth=1, label="optimum")
        ax.set_title(f"{n}/≤{k} ({setting})")
        ax.set_xlabel("nesil")
        ax.set_ylabel("en iyi fitness / optimum")
        ax.legend()
    fig.suptitle("Deney 4: GA yakınsaması (DNA ve seed ortalaması)")
    fig.tight_layout()
    save_fig(fig, folder / "fig_convergence.png", label)


def plot_gap(summary: pd.DataFrame, folder: Path, label: str) -> None:
    s = summary[summary["yontem"] != "Tam arama"]
    fig, ax = plt.subplots(figsize=(5, 3))
    labels = list(dict.fromkeys(s["senaryo"] + " " + s["ga_ayari"]))
    x = np.arange(len(labels))
    for i, method in enumerate(("GA", "Rastgele arama")):
        m = s[s["yontem"] == method]
        ax.bar(x + (i - 0.5) * 0.38, m["optimum_bulma_orani"], 0.38, label=method)
    ax.set_xticks(x, labels, rotation=15)
    ax.set_ylabel("optimumu bulma oranı")
    ax.set_ylim(0, 1.05)
    ax.legend()
    ax.set_title("Deney 4: optimumu bulma oranı (aynı bütçe)")
    fig.tight_layout()
    save_fig(fig, folder / "fig_optimum_rate.png", label)


def main(argv: list[str] | None = None) -> int:
    ap = parser(__doc__.splitlines()[0])
    ap.add_argument("--no-sensitivity", action="store_true", help="büyük GA bütçesi duyarlılığını atla")
    ap.add_argument("--stats-only", action="store_true",
                    help="koşuları tekrarlamadan mevcut runs.csv'den summary.csv ve wilcoxon.csv'yi yeniden hesapla")
    args = ap.parse_args(argv)
    folder = out_dir(args, NAME)
    if args.stats_only:
        return recompute_stats(folder)
    style()
    if args.quick:
        scenarios, lengths, dna_seeds, ga_seeds = ((10, 2), (25, 2)), (3000,), 1, 2
    else:
        scenarios, lengths, dna_seeds, ga_seeds = SCENARIOS, LENGTHS, DNA_SEEDS, GA_SEEDS
    catalog_dir = folder / "catalogs"
    catalog_files = catalogs.write(args.seed, catalog_dir)  # rebuilt from the documented rule (deterministic)
    fit_cfg = load_fitness_config()
    ga_cfg = load_ga_config()
    dnas = dna_set(lengths, dna_seeds, args.seed)
    seeds = [args.seed * 100 + i for i in range(ga_seeds)]
    runs, history = [], []
    t_start = time.perf_counter()
    settings = [("varsayilan", ga_cfg, scenarios)]
    if not args.quick and not args.no_sensitivity:
        settings.append(("pop50_nesil40", replace(ga_cfg, **BIG_GA), ((40, 5),)))
    for tag, cfg, scen in settings:
        for n, k in scen:
            catalog = catalogs.load(n, catalog_dir)
            for dna in dnas:
                r, h = run_scenario(dna, catalog, k, seeds, cfg, fit_cfg, tag)
                runs += r
                history += h
                print(f"[{NAME}] {tag} {n}/≤{k} {dna['dna']}: optimum {r[0]['optimum']:.4f}, tam arama {r[0]['sure_s']:.1f} s")
    labels = sorted({d["label"] for d in dnas})
    label = "+".join(labels)
    runs_df, hist_df = pd.DataFrame(runs), pd.DataFrame(history)
    summary = summarise(runs_df)
    stats = wilcoxon_table(runs_df)
    write_csv(runs_df, folder / "runs.csv", label)
    write_csv(hist_df, folder / "convergence.csv", label)
    write_csv(summary, folder / "summary.csv", label)
    write_csv(stats, folder / "wilcoxon.csv", label)
    plot_convergence(hist_df, folder, label)
    plot_gap(summary, folder, label)
    write_params(folder, "Deney 4 — GA ölçeklenmesi", {
        "seed": args.seed, "quick": args.quick, "senaryolar": [f"{n}/≤{k}" for n, k in scenarios],
        "dna_uzunluklari": list(lengths), "dna_seed_sayisi": dna_seeds, "ga_seedleri": seeds,
        "dna_listesi": [{"dna": d["dna"], "uzunluk": d["length"], "etiket": d["label"]} for d in dnas],
        "topoloji": "doğrusal", "fitness": fit_cfg.as_dict(), "ga": cfg_dict(ga_cfg),
        "duyarlilik_ga": BIG_GA if len(settings) > 1 else None, "rastgele_arama_butcesi": "GA koşusunun benzersiz değerlendirme sayısı",
        "kataloglar": [str(p.relative_to(ROOT)) if p.is_relative_to(ROOT) else str(p) for p in catalog_files],
        "katalog_kurali": catalogs.RULE, "toplam_sure_s": round(time.perf_counter() - t_start, 1)},
        label, notes=["Kataloglar deney kataloğudur, proje kataloğu değildir.",
                      "Wilcoxon işaretli sıra testi: GA ve rastgele aramanın aynı (DNA, seed) çiftlerindeki en iyi fitness farkları."])
    print(f"[{NAME}] bitti: {folder}")
    return 0


def recompute_stats(folder: Path) -> int:
    """Recompute the summary and Wilcoxon tables from an existing runs.csv (runs are not repeated)."""
    path = folder / "runs.csv"
    if not path.is_file():
        print(f"[{NAME}] {path} yok; önce tam koşu gerekir.")
        return 1
    runs_df = pd.read_csv(path, encoding="utf-8-sig", float_precision="round_trip")  # exact floats -> same ranks as the run
    label = "+".join(sorted(set(runs_df["veri_etiketi"])))
    write_csv(summarise(runs_df), folder / "summary.csv", label)
    write_csv(wilcoxon_table(runs_df), folder / "wilcoxon.csv", label)
    params = folder / "params.json"
    if params.is_file():
        data = json.loads(params.read_text(encoding="utf-8"))
        data.setdefault("notlar", []).append(
            f"{date.today().isoformat()}: summary/wilcoxon runs.csv'den yeniden hesaplandı (--stats-only; koşular tekrarlanmadı).")
        params.write_text(json.dumps(data, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"[{NAME}] istatistikler yeniden hesaplandı: {folder}")
    return 0


def cfg_dict(cfg: GAConfig) -> dict:
    return {f: getattr(cfg, f) for f in cfg.__dataclass_fields__}


if __name__ == "__main__":
    raise SystemExit(main())
