"""Deney 6 (gerçek veri) — classical method vs DigestTwin U-Net (v2), on gels the U-Net never saw.

Data: GelGenie (Aquilina et al., 2025), CC BY 4.0, Zenodo DOI 10.5281/zenodo.14641949, unpacked outside the
repository (default C:/GelVeri/gelgenie, ``--data``). Only images the U-Net saw neither in training nor in model
selection are used (CLAUDE.md, U-Net note):
  * "GelGenie test": test_images + test_masks of matthew_gels, matthew_gels_2, nathan_gels,
    quantitation_ladder_gels, stella_gels_for_finetuning (50 images);
  * "external": external_gels images + masks (25 images).

Labels: hand-drawn masks -> labels with scripts/import_gelgenie.py (same rules as Deney 2: component >= 10 px,
lane = bands overlapping >= 50 %). Methods (all settings from config/image.yaml, unchanged; no expected lane
count, as in Deney 2):
  a) klasik : classical lanes + classical bands
  b) unet   : lanes from the U-Net mask + U-Net bands
  c) ara    : classical lanes + U-Net bands (ablation: contribution of the lane finding)
Metrics: as Deney 2 (lane-based and lane-independent band TP/FP/FN, P/R/F1, tolerance config evaluate.tolerance_px),
pooled over images; pixel Dice of the U-Net mask; CPU time per image.

    python -m experiments.exp6_unet_klasik                 # full run (about 30-45 min on CPU)
    python -m experiments.exp6_unet_klasik --etiket-kontrol # only: labels == the 8 labels in the repository
    python -m experiments.exp6_unet_klasik --istatistik     # no new run: Wilcoxon from per_image.csv, ozet.md again

Statistics (as Deney 4): per-image band F1 (2TP / (2TP + FP + FN); images with no label and no detection are
dropped), paired two-sided Wilcoxon signed-rank test (zero_method "wilcox": tied pairs dropped) for a–b, a–c, b–c
in each subset, matched-pairs rank-biserial effect size r_rb; Holm correction over the 9 tests is given as well.
"""

from __future__ import annotations

import math
import os
import subprocess
import sys
import time
from collections.abc import Callable
from dataclasses import replace
from datetime import datetime
from importlib import metadata
from pathlib import Path

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import json  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.stats import wilcoxon  # noqa: E402

from digesttwin.image.bands import detect_bands  # noqa: E402
from digesttwin.image.evaluate import evaluate, transform_label  # noqa: E402
from digesttwin.image.labels import dump_label  # noqa: E402
from digesttwin.image.lanes import detect_lanes  # noqa: E402
from digesttwin.image.loader import load_image  # noqa: E402
from digesttwin.image.preprocess import preprocess  # noqa: E402
from digesttwin.image.settings import ImageConfig, load_image_config  # noqa: E402
from digesttwin.image.unet_bands import bands_from_mask, lanes_from_mask, network_input, unet_status  # noqa: E402
from experiments.common import ROOT, out_dir, parser, waiting, write_csv, write_params  # noqa: E402
from experiments.exp2_gelgenie import totals  # noqa: E402
from experiments.exp4_ga_scaling import EPS, rank_biserial  # noqa: E402
from scripts.import_gelgenie import GELGENIE_DIR, MIN_AREA, SOURCE, Pair, find_pairs, label_path, make_label, read_mask  # noqa: E402

NAME = "exp6_unet_klasik"
DATA_LABEL = "gerçek (GelGenie; U-Net'in görmediği görüntüler)"
DEFAULT_DATA = Path(os.environ.get("GELGENIE_FULL", "C:/GelVeri/gelgenie"))
TEST_FOLDERS = ("matthew_gels", "matthew_gels_2", "nathan_gels", "quantitation_ladder_gels", "stella_gels_for_finetuning")
EXTERNAL = "external_gels"
SUBSET_TEST, SUBSET_EXTERNAL = "GelGenie test", "external"
METHODS = {"klasik": "a) Klasik şerit + klasik bant", "unet": "b) U-Net şerit + U-Net bant",
           "ara": "c) Klasik şerit + U-Net bant (ablasyon)"}
# Sensitivity row: images that influenced a choice before this experiment (ozet.md notes A and B).
SEEN_BEFORE = {("nathan_gels", "*"), ("matthew_gels", "105"), ("matthew_gels", "13"),
               (EXTERNAL, "Picture3"), (EXTERNAL, "Picture5")}
NOTE_A = ("A) Klasik yöntemin ayarları Deney 2'de nathan_gels'in tamamında (37 görüntü) seçildi; nathan_gels'in "
          "4 test görüntüsü bu 37 görüntünün içindedir. Klasik yöntem bu 4 görüntüyü ayar sırasında görmüştür.")
NOTE_B = ("B) U-Net'in girdi biçimi (ters çevirmesiz, medyansız) bu kümedeki 4 görüntünün Dice değerine bakılarak "
          "seçildi (matthew_gels 105 ve 13, external Picture3 ve Picture5); maskeden şerit prototipine 105 ve "
          "Picture3 ile bakıldı (ayar değiştirilmedi).")
NOTE_SIZE = ("Dosya boyutu sınırı (config/image.yaml limits.max_file_mb, uygulamanın 5 MB yükleme sınırı) bu deneyde "
             "uygulanmadı: 14 görüntü 7–31 MB. Bu bir yükleme korumasıdır, analiz ayarı değildir; piksel sınırı "
             "(max_pixels) uygulandı. Uygulamadaki sınır değişmedi.")
NOTE_LANES = ("(i) Şerit kaynağının etkisi alt kümeye göre değişiyor: GelGenie test kümesinde klasik şerit + U-Net bant "
              "(c), external kümesinde U-Net şerit + U-Net bant (b) daha yüksek bant F1 verdi. Klasik şerit ayarları "
              "nathan_gels üzerinde seçildi; GelGenie readme'sine göre matthew_gels, matthew_gels_2 ve nathan_gels "
              "Dunn Lab görüntüleridir (GelGenie test kümesinin 50 görüntüsünden 43'ü). Klasik şerit bulma bu yüzden "
              "GelGenie test kümesinde avantajlı olabilir; bu incelenmedi.")
NOTE_RECALL = ("(ii) Recall'un tüm yöntemlerde düşük olmasının bir kısmı, birbirine değen bantların etikette tek bant "
               "sayılmasından (maske → etiket dönüşümü) kaynaklanabilir; bu incelenmedi.")
NOTE_DEFAULT = ("(iii) Uygulamanın varsayılanı b) U-Net şerit + U-Net bant olarak kaldı. Gerekçe (ekip değerlendirmesi, "
                "ölçülmedi): kullanıcıların jel fotoğrafları GelGenie test kümesinden çok external kümesine benziyor.")
PAIRS = (("klasik", "unet"), ("klasik", "ara"), ("unet", "ara"))
PAIR_NAMES = {"klasik": "a", "unet": "b", "ara": "c"}
TOTAL = "toplam"
TOTAL_SENS = "toplam (8 görüntü hariç)"
Predict = Callable[[np.ndarray, bool], np.ndarray]


def code_state() -> str:
    """Short HEAD hash, flagged when the code or config differs from it."""
    def git(*args: str) -> str:
        return subprocess.run(["git", *args], cwd=ROOT, capture_output=True, text=True, timeout=10).stdout.strip()
    try:
        dirty = git("status", "--porcelain", "--", "digesttwin", "config", "experiments", "scripts", "gel_model.py", "models")
        return git("rev-parse", "--short", "HEAD") + (" + kaydedilmemiş değişiklik" if dirty else "")
    except (OSError, subprocess.SubprocessError):
        return "bilinmiyor"


def select_pairs(root: Path) -> list[tuple[str, Pair]]:
    """(subset, pair) of the unseen images, in a fixed order."""
    pairs = find_pairs(root)[0] if root.is_dir() else []
    chosen = [(SUBSET_TEST, p) for p in pairs if p.dataset in TEST_FOLDERS and p.split == "test"]
    chosen += [(SUBSET_EXTERNAL, p) for p in pairs if p.dataset == EXTERNAL]
    return sorted(chosen, key=lambda sp: (sp[0] != SUBSET_TEST, sp[1].dataset, sp[1].image.name))


def seen_before(pair: Pair) -> bool:
    return (pair.dataset, "*") in SEEN_BEFORE or (pair.dataset, pair.image.stem) in SEEN_BEFORE


def label_check(root: Path, repo: Path = GELGENIE_DIR) -> pd.DataFrame:
    """Labels made here vs the label files already in the repository (Deney 2), as text."""
    rows = []
    for _, pair in select_pairs(root):
        existing = label_path(pair, repo / "labels")  # labels/<dataset>/<split>/<stem>.yaml
        if not existing.is_file():
            continue
        made = dump_label(make_label(pair, MIN_AREA, root)[0])
        rows.append({"veri_seti": pair.dataset, "goruntu": pair.image.name, "repo_etiketi": existing.relative_to(ROOT).as_posix(),
                     "birebir_ayni": made == existing.read_text(encoding="utf-8")})
    return pd.DataFrame(rows, columns=["veri_seti", "goruntu", "repo_etiketi", "birebir_ayni"])


def _counts(ev, n_label: int) -> dict:
    if ev is None:
        return {"serit_TP": 0, "serit_FP": 0, "serit_FN": n_label, "bant_TP": 0, "bant_FP": 0, "bant_FN": n_label}
    return {"serit_TP": ev.tp, "serit_FP": ev.fp, "serit_FN": ev.fn,
            "bant_TP": ev.band_free.tp, "bant_FP": ev.band_free.fp, "bant_FN": ev.band_free.fn}


def measure_image(subset: str, pair: Pair, root: Path, cfg: ImageConfig, predict: Predict) -> list[dict]:
    """Three rows (one per method) for one image; failures are written into the rows, never hidden."""
    label, _ = make_label(pair, MIN_AREA, root)
    n_band = sum(len(lane.bands) for lane in label.lanes)
    base = {"alt_kume": subset, "veri_seti": pair.dataset, "goruntu": pair.image.name,
            "onceden_bakildi": seen_before(pair), "serit_etiket": len(label.lanes), "bant_etiket": n_band}
    rows = {m: {**base, "yontem": m, "yontem_adi": METHODS[m], "serit_bulunan": 0, "bant_bulunan": 0,
                "sure_s": None, "dice": None, "dice_kesisim": None, "dice_tahmin": None, "dice_etiket": None, "hata": ""}
            for m in METHODS}
    evs: dict[str, object] = {m: None for m in METHODS}
    try:
        t0 = time.perf_counter()
        image = load_image(pair.image.read_bytes(), pair.image.name, cfg.limits)
        processed = preprocess(image.gray, cfg.preprocess)
        moved = transform_label(label, processed.to_processed)
        t_load = time.perf_counter() - t0
        t0 = time.perf_counter()
        lanes_c = list(detect_lanes(processed.image, cfg.lanes).lanes)
        bands_c = detect_bands(processed.image, lanes_c, cfg.bands, processed.gel_region)
        t_classic = time.perf_counter() - t0
    except Exception as exc:  # noqa: BLE001 - per-image failure is reported
        for r in rows.values():
            r["hata"] = f"{type(exc).__name__}: {exc}"
        return [{**r, **_counts(None, n_band)} for r in rows.values()]
    evs["klasik"] = evaluate(moved, lanes_c, bands_c, cfg.tolerance_px)
    rows["klasik"].update(serit_bulunan=len(lanes_c), bant_bulunan=len(bands_c), sure_s=t_load + t_classic)
    try:
        t0 = time.perf_counter()
        net_in, _ = network_input(image.gray, cfg.preprocess, cfg.unet)
        mask = predict(np.ascontiguousarray(net_in, dtype=np.float32), bool(cfg.unet.tta)).astype(bool)
        t_net = time.perf_counter() - t0
        t0 = time.perf_counter()
        lanes_u = list(lanes_from_mask(mask, cfg.lanes, cfg.unet).lanes)
        bands_u = bands_from_mask(mask, processed.image, lanes_u, cfg.bands, cfg.unet, processed.gel_region)
        t_unet = time.perf_counter() - t0
        t0 = time.perf_counter()
        bands_a = bands_from_mask(mask, processed.image, lanes_c, cfg.bands, cfg.unet, processed.gel_region)
        t_ara = time.perf_counter() - t0
    except Exception as exc:  # noqa: BLE001 - e.g. out of memory on a large image
        for m in ("unet", "ara"):
            rows[m]["hata"] = f"{type(exc).__name__}: {exc}"
    else:
        evs["unet"] = evaluate(moved, lanes_u, bands_u, cfg.tolerance_px)
        evs["ara"] = evaluate(moved, lanes_c, bands_a, cfg.tolerance_px)
        rows["unet"].update(serit_bulunan=len(lanes_u), bant_bulunan=len(bands_u), sure_s=t_load + t_net + t_unet)
        rows["ara"].update(serit_bulunan=len(lanes_c), bant_bulunan=len(bands_a),
                           sure_s=t_load + t_classic + t_net + t_ara)
        truth = read_mask(pair.mask)
        if truth.shape == mask.shape and cfg.preprocess.crop is None and not cfg.preprocess.rotate_deg:
            inter, s_pred, s_true = int((mask & truth).sum()), int(mask.sum()), int(truth.sum())
            dice = 2 * inter / (s_pred + s_true) if s_pred + s_true else None
            for m in ("unet", "ara"):
                rows[m].update(dice=dice, dice_kesisim=inter, dice_tahmin=s_pred, dice_etiket=s_true)
        else:
            for m in ("unet", "ara"):
                rows[m]["hata"] = f"Dice yok: maske boyutu {truth.shape} ≠ {mask.shape} veya kırpma/döndürme var"
    return [{**rows[m], **_counts(evs[m], n_band)} for m in METHODS]


def _group(df: pd.DataFrame, name: str, methods: dict[str, str] = METHODS) -> list[dict]:
    out = []
    for m in methods:
        d = df[df["yontem"] == m]
        if d.empty:
            continue
        dice = d.dropna(subset=["dice_kesisim"])
        pooled = (2 * dice["dice_kesisim"].sum() / (dice["dice_tahmin"].sum() + dice["dice_etiket"].sum())
                  if len(dice) and (dice["dice_tahmin"].sum() + dice["dice_etiket"].sum()) else None)
        out.append({"alt_kume": name, "yontem": m, "yontem_adi": methods[m], "n_goruntu": len(d),
                    "hata_sayisi": int((d["hata"] != "").sum()), **totals(d, "serit"), **totals(d, "bant"),
                    "dice_toplam": pooled if m != "klasik" else None,
                    "dice_ortalama": float(dice["dice"].mean()) if m != "klasik" and len(dice) else None,
                    "sure_medyan_s": float(d["sure_s"].median()) if d["sure_s"].notna().any() else None,
                    "sure_ortalama_s": float(d["sure_s"].mean()) if d["sure_s"].notna().any() else None})
    return out


def summarise(df: pd.DataFrame, methods: dict[str, str] = METHODS) -> pd.DataFrame:
    rows = []
    for subset in (SUBSET_TEST, SUBSET_EXTERNAL):
        rows += _group(df[df["alt_kume"] == subset], subset, methods)
    rows += _group(df, TOTAL, methods)
    rows += _group(df[~df["onceden_bakildi"].astype(bool)], TOTAL_SENS, methods)
    return pd.DataFrame(rows)


def _f(v, digits: int = 3) -> str:
    return "—" if v is None or (isinstance(v, float) and np.isnan(v)) else f"{v:.{digits}f}".replace(".", ",")


def band_f1(df: pd.DataFrame) -> pd.Series:
    """Per-row band F1 = 2TP / (2TP + FP + FN); NaN when the image has no label band and no detection."""
    den = 2 * df["bant_TP"] + df["bant_FP"] + df["bant_FN"]
    return (2 * df["bant_TP"] / den.where(den > 0)).astype(float)


def holm(pvalues: list[float | None]) -> list[float | None]:
    """Holm–Bonferroni adjusted p-values (None stays None)."""
    idx = [i for i, p in enumerate(pvalues) if p is not None]
    order = sorted(idx, key=lambda i: pvalues[i])
    out: list[float | None] = [None] * len(pvalues)
    running = 0.0
    for rank, i in enumerate(order):
        running = max(running, min(1.0, (len(order) - rank) * pvalues[i]))
        out[i] = running
    return out


def holm_column(stats: pd.DataFrame) -> str:
    return next(c for c in stats.columns if c.startswith("p_holm_"))


def wilcoxon_table(per: pd.DataFrame, pairs: tuple = PAIRS, names: dict[str, str] = PAIR_NAMES) -> pd.DataFrame:
    """Paired Wilcoxon tests of per-image band F1 (Deney 4 style), per subset and in total; Holm over all tests."""
    per = per.assign(bant_F1_goruntu=band_f1(per))
    wide = per.pivot_table(index=["alt_kume", "veri_seti", "goruntu"], columns="yontem", values="bant_F1_goruntu",
                           aggfunc="first").reset_index()
    rows = []
    for subset in (SUBSET_TEST, SUBSET_EXTERNAL, TOTAL):
        g = wide if subset == TOTAL else wide[wide["alt_kume"] == subset]
        for x, y in pairs:
            pair = g[[x, y]].dropna()
            diff = (pair[y] - pair[x]).to_numpy()
            wins, losses = int((diff > EPS).sum()), int((diff < -EPS).sum())
            ties = int(len(diff) - wins - losses)
            if wins + losses == 0:
                stat, p, note = None, None, "bütün çiftler eşit; test uygulanamaz"
            else:
                res = wilcoxon(diff, zero_method="wilcox", alternative="two-sided")
                stat, p, note = float(res.statistic), float(res.pvalue), "eşit çiftler testten çıkarıldı (wilcox)"
            rows.append({"alt_kume": subset, "karsilastirma": f"{names[x]}–{names[y]}", "x": x, "y": y,
                         "n_cift": len(diff), "y_iyi": wins, "x_iyi": losses, "esit": ties,
                         "medyan_x": float(np.median(pair[x])) if len(pair) else None,
                         "medyan_y": float(np.median(pair[y])) if len(pair) else None,
                         "medyan_fark_y_eksi_x": float(np.median(diff)) if len(diff) else None,
                         "wilcoxon_W": stat, "p": p, "etki_r_rb": rank_biserial(diff), "not": note})
    df = pd.DataFrame(rows)
    df[f"p_holm_{len(df)}_test"] = holm(df["p"].where(df["p"].notna(), None).tolist())
    return df


def _p(v) -> str:
    if v is None or (isinstance(v, float) and np.isnan(v)):
        return "—"
    return f"{v:.2e}".replace(".", ",") if v < 0.001 else _f(v)


def wilcoxon_md(stats: pd.DataFrame) -> list[str]:
    col = holm_column(stats)
    n_tests = len(stats)
    lines = ["", "#### Görüntü başına bant F1: eşleştirilmiş Wilcoxon işaretli sıra testi\n",
             "Fark = ikinci yöntem − birinci yöntem (ör. a–b: b − a); r_rb > 0 ikinci yöntemin lehine.\n",
             "| Alt küme | Karşılaştırma | n çift | ikinci iyi / birinci iyi / eşit | Medyan F1 (birinci → ikinci) | "
             f"Medyan fark | W | p | p (Holm, {n_tests} test) | r_rb |",
             "|---|---|---|---|---|---|---|---|---|---|"]
    for r in stats.to_dict("records"):
        lines.append(f"| {r['alt_kume']} | {r['karsilastirma']} | {r['n_cift']} | {r['y_iyi']} / {r['x_iyi']} / "
                     f"{r['esit']} | {_f(r['medyan_x'])} → {_f(r['medyan_y'])} | {_f(r['medyan_fark_y_eksi_x'])} | "
                     f"{_f(r['wilcoxon_W'], 1)} | {_p(r['p'])} | {_p(r[col])} | {_f(r['etki_r_rb'])} |")
    lines += ["", "- Görüntü başına bant F1 = 2TP / (2TP + FP + FN); etiket bandı ve tespiti olmayan görüntü çıkarılır. "
              "İki taraflı test; eşit çiftler testten çıkarılır (zero_method = wilcox), Deney 4 ile aynı. Etki "
              "büyüklüğü eşleştirilmiş sıra-biserial korelasyon (r_rb). Holm düzeltmesi "
              f"{n_tests} testin tamamı üzerinden.",
              "- Toplam satırı iki alt kümenin görüntülerini birlikte test eder; alt kümeler bağımsız değildir "
              "(toplam, alt kümeleri içerir)."]
    return lines


def write_summary_md(summary: pd.DataFrame, folder: Path, state: str, cfg: ImageConfig, extra: list[str],
                     stats: pd.DataFrame | None = None) -> Path:
    lines = [f"### Deney 6 — Klasik yöntem ile DigestTwin U-Net (v2) karşılaştırması\n",
             f"Veri: {DATA_LABEL}. Kod: `{state}`. Ayarlar: `config/image.yaml` (değiştirilmedi); tolerans "
             f"{_f(cfg.tolerance_px, 0)} px; TTA {'açık' if cfg.unet.tta else 'kapalı'}; CPU.\n",
             "| Alt küme | Yöntem | n | Bant P | Bant R | Bant F1 | Şerit P | Şerit R | Şerit F1 | Dice (toplam / ort.) | Süre medyan (s) |",
             "|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in summary.itertuples(index=False):
        dice = "—" if r.yontem == "klasik" else f"{_f(r.dice_toplam)} / {_f(r.dice_ortalama)}"
        lines.append(f"| {r.alt_kume} | {r.yontem_adi} | {r.n_goruntu} | {_f(r.bant_P)} | {_f(r.bant_R)} | "
                     f"{_f(r.bant_F1)} | {_f(r.serit_P)} | {_f(r.serit_R)} | {_f(r.serit_F1)} | {dice} | "
                     f"{_f(r.sure_medyan_s, 1)} |")
    errors = int(summary[summary["alt_kume"] == TOTAL]["hata_sayisi"].sum())
    notes = [
        "Görüntüler U-Net'in eğitimde ve model seçiminde görmediği görüntülerdir: 5 klasörün test_images kısmı "
        "(50) ve external_gels (25).",
        "Etiketler GelGenie el çizimi maskelerinden Deney 2 ile aynı kurallarla otomatik türetildi "
        "(scripts/import_gelgenie.py); şeritler maskeden türetildiği için yaklaşıktır, birbirine değen bantlar tek "
        "bant sayılır.",
        "Bant ölçütü şeritten bağımsızdır; şerit ölçütü önce şerit eşleşmesi ister (Deney 2 ile aynı). Değerler tüm "
        "görüntülerin TP/FP/FN toplamından hesaplanır. Beklenen şerit sayısı etiketten verilmedi.",
        "Dice: U-Net maskesi ile el çizimi maske arasında piksel düzeyinde; 'toplam' bütün piksellerden, 'ort.' "
        "görüntü başına ortalama. Klasik yöntemin maskesi olmadığı için onda yok; c) satırı aynı maskeyi kullanır.",
        "Süre: görüntü başına, okuma + ön işleme dahil; c) klasik şerit ve U-Net çıkarımının toplamıdır.",
        NOTE_A, NOTE_B, NOTE_SIZE, NOTE_LANES, NOTE_RECALL, NOTE_DEFAULT,
        f"'{TOTAL_SENS}' satırı bu 8 görüntü (nathan_gels test 4 + matthew_gels 105, 13 + external Picture3, "
        "Picture5) çıkarılarak hesaplandı.",
        f"Hata veren görüntü-yöntem satırı: {errors} (per_image.csv 'hata' sütunu).",
        f"Kaynak: {SOURCE}.", *extra]
    lines += ["", *[f"- {n}" for n in notes]]
    if stats is not None:
        lines += wilcoxon_md(stats)
    path = folder / "ozet.md"
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def torch_predict(image: np.ndarray, tta: bool) -> np.ndarray:
    import gel_model  # torch is imported only here

    return gel_model.predict_probability(image, tta=tta) > gel_model.ESIK


def experiment_config(cfg: ImageConfig) -> ImageConfig:
    """Same analysis settings; only the upload file-size limit is lifted (NOTE_SIZE). The pixel limit stays."""
    return replace(cfg, limits=replace(cfg.limits, max_file_mb=math.inf))


def run(root: Path, folder: Path, cfg: ImageConfig, predict: Predict, limit: int | None = None) -> pd.DataFrame | None:
    cfg = experiment_config(cfg)
    chosen = select_pairs(root)[:limit] if limit else select_pairs(root)
    if not chosen:
        waiting(folder, "Deney 6 — U-Net / klasik", f"Görüntü bulunamadı ({root}); --data ile GelGenie klasörünü verin.")
        return None
    state = code_state()
    rows: list[dict] = []
    start = time.perf_counter()
    for i, (subset, pair) in enumerate(chosen, start=1):
        rows += measure_image(subset, pair, root, cfg, predict)
        print(f"[{i}/{len(chosen)}] {pair.dataset}/{pair.image.name} ({time.perf_counter() - start:.0f} s)", flush=True)
    df = pd.DataFrame(rows)
    summary = summarise(df)
    write_csv(df, folder / "per_image.csv", DATA_LABEL)
    write_csv(summary, folder / "summary.csv", DATA_LABEL)
    write_csv(summary[summary["yontem"] != "klasik"][["alt_kume", "yontem", "n_goruntu", "dice_toplam", "dice_ortalama"]],
              folder / "dice.csv", DATA_LABEL)
    try:
        torch_version = metadata.version("torch")
    except metadata.PackageNotFoundError:
        torch_version = None
    extra = [] if limit is None else [f"Sınırlı koşu: ilk {limit} görüntü (test amaçlı; makale sonucu değil)."]
    stats = wilcoxon_table(df)
    write_csv(stats, folder / "wilcoxon.csv", DATA_LABEL)
    write_summary_md(summary, folder, state, cfg, extra, stats)
    write_params(folder, "Deney 6 — klasik / DigestTwin U-Net (v2)", {
        "kod": state, "veri_koku": str(root), "n_goruntu": len(chosen), "yontemler": METHODS,
        "tolerans_px": cfg.tolerance_px, "goruntu_ayarlari": "config/image.yaml (değiştirilmedi)",
        "dosya_boyutu_siniri": "uygulanmadı (yalnız bu deney)", "piksel_siniri": cfg.limits.max_pixels,
        "unet": {"model": cfg.unet.model_file, "girdi": cfg.unet.input, "tta": cfg.unet.tta}, "torch": torch_version,
        "etiket": f"scripts/import_gelgenie.py (min_area {MIN_AREA})", "kaynak": SOURCE,
        "toplam_sure_s": round(time.perf_counter() - start, 1), "sinirli_kosu": limit},
        DATA_LABEL, notes=[NOTE_A, NOTE_B, NOTE_SIZE, *extra])
    with (folder / "kosular.log").open("a", encoding="utf-8") as log:
        log.write(f"{datetime.now().isoformat(timespec='seconds')}\t{state}\tn={len(chosen)}"
                  f"{'' if limit is None else f' (sınırlı: {limit})'}\n")
    return summary


def stats_only(folder: Path) -> int:
    """Wilcoxon and ozet.md from the saved per_image.csv / summary.csv / params.json (no new run)."""
    files = [folder / n for n in ("per_image.csv", "summary.csv", "params.json")]
    if not all(f.is_file() for f in files):
        print(f"Kayıtlı koşu yok ({folder}); önce tam koşu gerekir.")
        return 1
    per = pd.read_csv(files[0], encoding="utf-8-sig").fillna({"hata": ""})
    summary = pd.read_csv(files[1], encoding="utf-8-sig")
    params = json.loads(files[2].read_text(encoding="utf-8"))["parametreler"]
    stats = wilcoxon_table(per)
    write_csv(stats, folder / "wilcoxon.csv", DATA_LABEL)
    cfg = experiment_config(load_image_config())
    extra = [] if params.get("sinirli_kosu") is None else [f"Sınırlı koşu: ilk {params['sinirli_kosu']} görüntü."]
    extra.append(f"İstatistik ve notlar {datetime.now().date().isoformat()} tarihinde kayıtlı per_image.csv'den "
                 f"yeniden yazıldı (kod {code_state()}; koşu tekrarlanmadı).")
    write_summary_md(summary, folder, params["kod"], cfg, extra, stats)
    with (folder / "kosular.log").open("a", encoding="utf-8") as log:
        log.write(f"{datetime.now().isoformat(timespec='seconds')}\t{code_state()}\tistatistik: wilcoxon.csv ve ozet.md "
                  f"kayıtlı per_image.csv'den (koşu {params['kod']}; yeni koşu yok)\n")
    print(stats[["alt_kume", "karsilastirma", "n_cift", "medyan_fark_y_eksi_x", "p", holm_column(stats), "etki_r_rb"]]
          .to_string(index=False))
    return 0


def main(argv: list[str] | None = None) -> int:
    p = parser("Deney 6: klasik yöntem ile DigestTwin U-Net (v2), U-Net'in görmediği GelGenie görüntülerinde")
    p.add_argument("--data", type=Path, default=DEFAULT_DATA, help="açılmış GelGenie klasörü")
    p.add_argument("--etiket-kontrol", action="store_true", help="yalnız etiketlerin repodakilerle aynılığını göster")
    p.add_argument("--limit", type=int, default=None, help="yalnız ilk N görüntü (test için)")
    p.add_argument("--istatistik", action="store_true", help="yeni koşu yok: kayıtlı per_image.csv'den Wilcoxon + ozet.md")
    args = p.parse_args(argv)
    if args.istatistik:
        return stats_only(out_dir(args, NAME))
    if args.etiket_kontrol:
        check = label_check(args.data)
        print(check.to_string(index=False) if len(check) else "Repoda karşılaştırılacak etiket yok.")
        return 0 if len(check) and bool(check["birebir_ayni"].all()) else 1
    folder = out_dir(args, NAME)
    cfg = load_image_config()
    ok, reason = unet_status(cfg.unet)
    if not ok:
        waiting(folder, "Deney 6 — U-Net / klasik", f"DigestTwin U-Net (v2) çalıştırılamıyor: {reason}.")
        return 0
    summary = run(args.data, folder, cfg, torch_predict, args.limit)
    if summary is not None:
        print(summary[["alt_kume", "yontem", "bant_F1", "serit_F1", "dice_toplam", "sure_medyan_s"]].to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
