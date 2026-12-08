"""Paper tables (Markdown + CSV) and figures (one style, 300 dpi) from the CSV files under results/.

Missing inputs are reported, never invented. Every table keeps its data label column.

Band edge rule (2026-12-08): results that depend on band detection (Deney 2, Deney 2–3 synthetic,
Deney 3 real, calibration ablation, Deney 5) are produced with the final setting
(config/image.yaml edge_margin_px). The earlier outputs are kept in ``<experiment>/k0_kenar_oncesi/``
and every such table carries them as "kenar kuralı öncesi (k=0)" rows or "(k=0)" columns.
Deney 4 (GA) and the fuzzy ablation do not use band detection.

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

from digesttwin.image.settings import load_image_config  # noqa: E402
from experiments.common import RESULTS, out_dir, parser, save_fig, style, write_params  # noqa: E402

NAME = "paper"
K0_DIR = "k0_kenar_oncesi"
K0 = "kenar kuralı öncesi (k=0)"


def final_label() -> str:
    return f"nihai (k={load_image_config().bands.edge_margin_px})"


def with_k0(new: pd.DataFrame, old: pd.DataFrame | None) -> pd.DataFrame:
    """Rows of the final run, then the same table before the edge rule (column ``kenar_kurali``)."""
    out = new.copy()
    out.insert(1 if "veri_etiketi" in out.columns else 0, "kenar_kurali", final_label())
    if old is None:
        return out
    prev = old[[c for c in new.columns if c in old.columns]].copy()
    prev.insert(1 if "veri_etiketi" in prev.columns else 0, "kenar_kurali", K0)
    return pd.concat([out, prev], ignore_index=True)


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


def table(df: pd.DataFrame, name: str, title: str, folder: Path, made: list[str], note: str = "") -> None:
    df.to_csv(folder / f"{name}.csv", index=False, encoding="utf-8-sig")
    (folder / f"{name}.md").write_text(f"### {title}\n\n{md_table(df)}\n" + (f"\n{note}\n" if note else ""), encoding="utf-8")
    made.append(f"{name}.md/.csv")


def _bands_total(counts: object) -> int | None:
    """Sum of 'serit_bant_sayilari' ("18;18;19") = bands detected in all lanes of the image."""
    return sum(int(x) for x in str(counts).split(";")) if isinstance(counts, str) and counts else None


def exp3_per_image(new: pd.DataFrame, old: pd.DataFrame) -> pd.DataFrame:
    """Deney 3 (gerçek), evaluation, end to end, local interpolation: per image, k = 0 vs final k.

    Images measured with either setting; 'kaybolan_bant' = bands detected in all lanes at k = 0 minus at final k."""
    def pick(d: pd.DataFrame) -> pd.DataFrame:
        return d[(d["asama"] == "değerlendirme") & d["seviye"].str.startswith("b)") & d["yontem"].str.startswith("yerel interp")]
    k = load_image_config().bands.edge_margin_px
    m = pick(old).merge(pick(new), on="goruntu", suffixes=("_0", "_k"))
    m = m[(m["durum_0"] == "ölçüldü") | (m["durum_k"] == "ölçüldü")]
    out = pd.DataFrame({
        "veri_etiketi": m["veri_etiketi_k"] if "veri_etiketi_k" in m else "gerçek veri (GelGenie, CC BY 4.0)",
        "goruntu": m["goruntu"],
        "k0_medyan_mutlak_yuzde": m["hata_medyan_mutlak_yuzde_0"], "k0_ort_mutlak_yuzde": m["hata_ort_mutlak_yuzde_0"],
        f"k{k}_medyan_mutlak_yuzde": m["hata_medyan_mutlak_yuzde_k"], f"k{k}_ort_mutlak_yuzde": m["hata_ort_mutlak_yuzde_k"],
        "kaybolan_bant": m["serit_bant_sayilari_0"].map(_bands_total) - m["serit_bant_sayilari_k"].map(_bands_total),
        "k0_olculen_bant": m["olculen_bant_0"], f"k{k}_olculen_bant": m["olculen_bant_k"],
        "k0_seritler (kal./bilinmeyen)": m["kalibrasyon_seridi_0"].astype("Int64").astype(str) + "/" + m["bilinmeyen_serit_0"].astype("Int64").astype(str),
        f"k{k}_seritler (kal./bilinmeyen)": m["kalibrasyon_seridi_k"].astype("Int64").astype(str) + "/" + m["bilinmeyen_serit_k"].astype("Int64").astype(str),
    })
    out["medyan_fark_puan"] = (out[f"k{k}_medyan_mutlak_yuzde"] - out["k0_medyan_mutlak_yuzde"]).round(2)
    return out.reset_index(drop=True)


EXP3_NOTE = (
    "**Not (makale için):** Kenar kuralı (k = 30 px) yanlış pozitif bantları azalttı (Deney 2 test kümesi: "
    "668 → 606 FP; doğru tespit 3 788 → 3 781; aynı kod sürümüyle tek seferlik karşılaştırma). Deney 3'te (gerçek, uçtan uca, yerel interpolasyon) ölçülen 6 "
    "görüntünün 4'ünde sonuç değişmedi; kötüleşme iki görüntüden geldi. 4_Thermo'da kural jel kenarına 30 px'ten "
    "yakın 13 merdiven bandını eledi; şeritlerdeki bant sayısı değişince otomatik olarak seçilen kalibrasyon/bilinmeyen "
    "şerit çifti değişti ve medyan |% hata| %0,17'den %21,92'ye çıktı. k = 0'da zaten hatalı eşlenmiş olan "
    "10_Thermo'da (%24,81) hata %35,12'ye yükseldi. Yani kural, merdiven bantları jel kenarına yakın olan "
    "görüntülerde kalibrasyonu bozabildi (ödünleşim); bu etki, bant sayısına dayanan otomatik şerit seçimiyle "
    "büyüdü. Maske konumlarıyla yapılan ölçüm (seviye a) kuraldan etkilenmedi.")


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
    s23_k0 = _read(res / "exp23" / K0_DIR / "summary.csv")
    if s23 is not None:
        t23 = s23[["veri_etiketi", "gurultu_ss", "bulaniklik_sigma", "n_goruntu", "precision", "recall", "F1", "serit_dogru_orani",
                   "R2_ort", "LOO_ort_yuzde", "bp_hata_medyan_yuzde"]].copy()
        if s23_k0 is not None:  # comparison columns: the same grid cell before the edge rule
            k0 = s23_k0[["gurultu_ss", "bulaniklik_sigma", "precision", "recall", "F1", "bp_hata_medyan_yuzde"]].rename(
                columns={c: f"{c} (k=0)" for c in ("precision", "recall", "F1", "bp_hata_medyan_yuzde")})
            t23 = t23.merge(k0, on=["gurultu_ss", "bulaniklik_sigma"], how="left")
        table(t23, "tablo_deney23", f"Deney 2–3: bant tespiti ve kalibrasyon ({final_label()}; (k=0) sütunları: {K0})",
              folder, made)
        fig, axes = plt.subplots(1, 2, figsize=(7, 2.8))
        for i, (b, g) in enumerate(s23.groupby("bulaniklik_sigma")):
            colour = f"C{i}"
            axes[0].plot(g["gurultu_ss"], g["F1"], marker="o", color=colour, label=f"σ={b:g}")
            axes[1].plot(g["gurultu_ss"], g["bp_hata_medyan_yuzde"], marker="o", color=colour, label=f"σ={b:g}")
            if s23_k0 is not None:
                h = s23_k0[s23_k0["bulaniklik_sigma"] == b]
                axes[0].plot(h["gurultu_ss"], h["F1"], ls="--", lw=0.8, color=colour, alpha=0.7)
                axes[1].plot(h["gurultu_ss"], h["bp_hata_medyan_yuzde"], ls="--", lw=0.8, color=colour, alpha=0.7)
        axes[0].set(xlabel="gürültü (SS)", ylabel="F1", title="Bant tespiti")
        axes[1].set(xlabel="gürültü (SS)", ylabel="medyan |% bp hatası|", title="Kalibrasyon")
        axes[0].legend(title=f"düz: {final_label()}; kesikli: k=0", title_fontsize=6)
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
        table(with_k0(ca, _read(res / "ablation" / K0_DIR / "calibration_ablation_summary.csv")), "tablo_ablasyon_kalibrasyon",
              "Ablasyon: kalibrasyonlu ve kalibrasyonsuz bp tahmini", folder, made)
    e2 = _read(res / "exp2_gelgenie" / "once_sonra.csv")
    if e2 is not None:
        from experiments.exp2_gelgenie import TEST_K0_NOTE
        table(e2, "tablo_deney2_gelgenie", "Deney 2 (gerçek, GelGenie): merdivensiz tespit, önce / sonra ve kenar kuralı",
              folder, made, note=TEST_K0_NOTE)
    else:
        missing.append("exp2_gelgenie/once_sonra.csv")
    e3 = _read(res / "exp3_real" / "summary.csv")
    if e3 is not None:
        cols3 = [c for c in ("veri_etiketi", "asama", "seviye", "yontem", "n_goruntu", "n_olculen", "n_bant", "kalibrasyon_disi_bant",
                             "uyum_basarisiz_bant", "hata_ort_mutlak_yuzde", "hata_medyan_mutlak_yuzde", "hata_maks_mutlak_yuzde")
                 if c in e3.columns]
        table(with_k0(e3[cols3], _read(res / "exp3_real" / K0_DIR / "summary.csv")), "tablo_deney3_gercek",
              "Deney 3 (gerçek, GelGenie): merdivene karşı merdiven kalibrasyonu", folder, made, note=EXP3_NOTE)
        p3, p3_k0 = _read(res / "exp3_real" / "per_image.csv"), _read(res / "exp3_real" / K0_DIR / "per_image.csv")
        if p3 is not None and p3_k0 is not None:
            table(exp3_per_image(p3, p3_k0), "tablo_deney3_gercek_goruntu",
                  "Deney 3 (gerçek): görüntü başına, uçtan uca, yerel interpolasyon — kenar kuralı öncesi (k=0) / nihai",
                  folder, made, note="Kaybolan bant: görüntünün tüm şeritlerinde k = 0'da bulunan bant sayısı eksi nihai "
                                     "ayarda bulunan. Yalnız bir ayarda bile ölçülen görüntüler listelenir.\n\n" + EXP3_NOTE)
        else:
            missing.append("exp3_real/per_image.csv veya k0_kenar_oncesi/per_image.csv")
    else:
        missing.append("exp3_real/summary.csv")
    e1, e5 = _read(res / "exp1" / "comparison.csv"), _read(res / "exp5" / "cases.csv")
    if e1 is not None:
        table(e1, "tablo_deney1", "Deney 1: NEB referanslarıyla 01 doğrulaması (NEBcutter V3 + NEB haritaları)", folder, made,
              note="Kaynaklar: NEBcutter V3; NEB harita PDF'leri (yalnız 1–2 kez kesen enzimler + 'no sites' listesi); "
                   "NEB 'Location of Sites' PDF'leri (tüm kesim yerleri; yalnız pUC19 ve pBR322, λ için belge yok). "
                   "Haritada olmayan enzim için kesim sayısı tahmin edilmez (sonuc: 'referans yok'). λ haritası "
                   "cI857ind1 Sam7 içindir; 37584 HindIII kesimi NC_001416.1'de yok ('bilinen tür farkı'). Harita "
                   "koordinatı = üst iplikte kesimden önceki son baz; 'Location of Sites' koordinatı = tanıma dizisinin "
                   "5' ilk bazı, + fst5 − 1 ile dönüştürüldü (ham_konumlar sütunu; elle kontrol: "
                   "data/references/neb_harita_kesimleri.yaml).")
    else:
        missing.append("exp1/comparison.csv (veri bekleniyor)")
    if e5 is not None:
        table(with_k0(e5, _read(res / "exp5" / K0_DIR / "cases.csv")), "tablo_deney5", "Deney 5: uçtan uca", folder, made)
    write_params(folder, "Makale tabloları ve şekilleri", {"girdi": str(res), "uretilen": made, "eksik": missing}, "karışık (her tabloda veri_etiketi)",
                 notes=["Eksik girdiler uydurulmaz; ilgili tablo/şekil üretilmez.",
                        f"Bant tespitine bağlı tablolar {final_label()} ile; karşılaştırma: {K0} "
                        f"(<deney>/{K0_DIR}/). Deney 4 ve bulanık ablasyon bant tespitine bağlı değil.",
                        "Literatür jeli testi (exp3_literature) burada yok: resmi sonucu k=0 (kör, tek seferlik)."])
    print(f"[{NAME}] üretilen: {len(made)}; eksik: {', '.join(missing) or 'yok'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
