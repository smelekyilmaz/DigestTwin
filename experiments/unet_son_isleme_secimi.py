"""U-Net mask post-processing: choose the settings on the GelGenie validation images.

Images: val_images + val_masks of matthew_gels, matthew_gels_2, nathan_gels, quantitation_ladder_gels,
stella_gels_for_finetuning (47 images; default C:/GelVeri/gelgenie, ``--data``). They are not in Deney 6. The U-Net
used them for MODEL SELECTION (not for training), so they are not unseen data for the network; they are the set
reserved for choosing post-processing settings.

Labels as Deney 2 / 6 (scripts/import_gelgenie.py). Method: b) U-Net lanes + U-Net bands from the post-processed
mask. Metric: pooled band F1 (lane-independent, tolerance config evaluate.tolerance_px).

Grid (fixed before the run): min_area_px in {0, 10, 20, 40, 80} x {no split} + {split: prominence in
{0.05, 0.10, 0.20} x min distance in {3, 5, 8} px} = 50 settings.
Rule (fixed before the run): the highest validation band F1; if it beats no post-processing by less than 0.005,
no post-processing is chosen; ties go to the simpler setting.

    python -m experiments.unet_son_isleme_secimi                       # models/digesttwin_unet_v2.pt
    python -m experiments.unet_son_isleme_secimi --model models/digesttwin_unet_v5.pt
"""

from __future__ import annotations

import json
import sys
import time
from collections.abc import Callable
from datetime import datetime
from pathlib import Path

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from digesttwin.image.evaluate import evaluate, transform_label  # noqa: E402
from digesttwin.image.loader import load_image  # noqa: E402
from digesttwin.image.preprocess import preprocess  # noqa: E402
from digesttwin.image.settings import ImageConfig, load_image_config  # noqa: E402
from digesttwin.image.unet_bands import bands_from_mask, lanes_from_mask, network_input  # noqa: E402
from digesttwin.image.unet_post import OFF, PostSettings, clean_mask  # noqa: E402
from experiments.common import ROOT, RESULTS, parser, waiting, write_csv, write_params  # noqa: E402
from experiments.exp2_gelgenie import totals  # noqa: E402
from experiments.exp6_unet_klasik import DEFAULT_DATA, TEST_FOLDERS, code_state, experiment_config  # noqa: E402
from experiments.unet_common import DEFAULT_CACHE, ProbPredictor, file_sha256  # noqa: E402
from scripts.import_gelgenie import MIN_AREA, SOURCE, Pair, find_pairs, make_label  # noqa: E402

NAME = "unet_son_isleme"
DATA_LABEL = "gerçek (GelGenie val; U-Net'in model seçiminde kullanıldı)"
MIN_AREAS = (0, 10, 20, 40, 80)
PROMINENCES = (0.05, 0.10, 0.20)
DISTANCES = (3, 5, 8)
MIN_GAIN = 0.005
NOTE_VAL = ("Val görüntüleri (5 klasörün val_images kısmı, 47) U-Net'in eğitiminde kullanılmadı ama MODEL SEÇİMİNDE "
            "kullanıldı; ağ için tamamen görülmemiş değildir. Deney 6'da yoktur; son işleme ayarı yalnızca bunlarda "
            "seçildi.")
Prob = Callable[[np.ndarray, bool], np.ndarray]


def grid() -> list[PostSettings]:
    out = []
    for area in MIN_AREAS:
        out.append(PostSettings(area, False))
        out += [PostSettings(area, True, prom, dist) for prom in PROMINENCES for dist in DISTANCES]
    return out


def simplicity(post: PostSettings) -> tuple:
    """Smaller = simpler: no split first, then smaller area, then more conservative split (higher prominence)."""
    return (post.split, post.min_area_px, -post.split_prominence if post.split else 0.0,
            -post.split_min_distance_px if post.split else 0)


def rank_key(post: PostSettings, f1: float) -> tuple:
    """Order of the rule: higher F1 first, then the simpler setting (used for the choice and for the tables)."""
    return (-round(f1, 12), simplicity(post))


def ordered(table: pd.DataFrame) -> pd.DataFrame:
    keys = [rank_key(PostSettings.from_dict(r), float(r["bant_F1"])) for r in table.to_dict("records")]
    return table.iloc[sorted(range(len(table)), key=keys.__getitem__)]


def choose(table: pd.DataFrame) -> tuple[PostSettings, str]:
    """The fixed rule; ``table`` has one row per setting with the PostSettings columns and bant_F1."""
    rows = [(PostSettings.from_dict(r), float(r["bant_F1"])) for r in table.to_dict("records")]
    base = next(f1 for post, f1 in rows if post.is_off)
    best_post, best_f1 = sorted(rows, key=lambda pf: rank_key(*pf))[0]
    n_tied = sum(round(f1, 12) == round(best_f1, 12) for _, f1 in rows)
    best = (f"en iyi ayar: {best_post.label()}, F1 {best_f1:.4f}" if n_tied == 1 else
            f"en iyi F1 {best_f1:.4f}; bu F1'e {n_tied} ayar eşit olarak sahip, kurala göre en basiti: "
            f"{best_post.label()}")
    if best_f1 - base < MIN_GAIN:
        return OFF, (f"{best}; son işlemesiz F1 {base:.4f}, fark {best_f1 - base:+.4f} < {MIN_GAIN}; "
                     "son işleme yok seçildi")
    return best_post, f"{best}; son işlemesiz F1 {base:.4f}, fark {best_f1 - base:+.4f}"


def val_pairs(root: Path) -> list[Pair]:
    pairs = find_pairs(root)[0] if root.is_dir() else []
    return sorted((p for p in pairs if p.dataset in TEST_FOLDERS and p.split == "val"),
                  key=lambda p: (p.dataset, p.image.name))


def evaluate_grid(pairs: list[Pair], root: Path, cfg: ImageConfig, prob_fn: Prob, threshold: float,
                  settings: list[PostSettings]) -> tuple[pd.DataFrame, pd.DataFrame]:
    """(per-image counts for every setting, pooled table). The network runs once per image."""
    rows = []
    start = time.perf_counter()
    for i, pair in enumerate(pairs, start=1):
        label, _ = make_label(pair, MIN_AREA, root)
        n_band = sum(len(lane.bands) for lane in label.lanes)
        base = {"veri_seti": pair.dataset, "goruntu": pair.image.name, "bant_etiket": n_band}
        try:
            image = load_image(pair.image.read_bytes(), pair.image.name, cfg.limits)
            processed = preprocess(image.gray, cfg.preprocess)
            moved = transform_label(label, processed.to_processed)
            net_in, _ = network_input(image.gray, cfg.preprocess, cfg.unet)
            prob = prob_fn(net_in, bool(cfg.unet.tta))
        except Exception as exc:  # noqa: BLE001 - reported per image
            for k, post in enumerate(settings):
                rows.append({**base, "ayar": k, **post.as_dict(), "bant_TP": 0, "bant_FP": 0, "bant_FN": n_band,
                             "serit_TP": 0, "serit_FP": 0, "serit_FN": n_band, "hata": f"{type(exc).__name__}: {exc}"})
            continue
        raw = prob > threshold
        for k, post in enumerate(settings):
            mask = clean_mask(raw, post)
            lanes = list(lanes_from_mask(mask, cfg.lanes, cfg.unet).lanes)
            bands = bands_from_mask(mask, processed.image, lanes, cfg.bands, cfg.unet, processed.gel_region,
                                    prob=prob, post=post)
            ev = evaluate(moved, lanes, bands, cfg.tolerance_px)
            rows.append({**base, "ayar": k, **post.as_dict(), "bant_TP": ev.band_free.tp, "bant_FP": ev.band_free.fp,
                         "bant_FN": ev.band_free.fn, "serit_TP": ev.tp, "serit_FP": ev.fp, "serit_FN": ev.fn, "hata": ""})
        print(f"[{i}/{len(pairs)}] {pair.dataset}/{pair.image.name} ({time.perf_counter() - start:.0f} s)", flush=True)
    per = pd.DataFrame(rows)
    table = []
    for k, post in enumerate(settings):
        d = per[per["ayar"] == k]
        table.append({"ayar": k, **post.as_dict(), "aciklama": post.label(), **totals(d, "bant"), **totals(d, "serit")})
    return per, pd.DataFrame(table)


def write_summary(folder: Path, table: pd.DataFrame, chosen: PostSettings, reason: str, model: dict, state: str,
                  n_images: int, errors: int, extra: list[str] = ()) -> Path:
    """ozet.md: top 10 in the order of the rule (F1, then simplicity), tied F1 values marked."""
    base = table[(table["min_area_px"] == 0) & (~table["split"].astype(bool))].iloc[0]
    top = ordered(table).head(10)
    best_f1 = round(float(table["bant_F1"].max()), 12)
    n_tied = int((table["bant_F1"].round(12) == best_f1).sum())
    lines = [f"### U-Net son işleme ayar seçimi ({model['dosya']})\n",
             f"Veri: {DATA_LABEL}, n = {n_images}. Kod: `{state}`. Model SHA-256: `{model['sha256'][:16]}…`.\n",
             f"**Seçilen:** {chosen.label()}. Gerekçe: {reason}.\n",
             "Sıra kuralın sırasıdır: önce bant F1 (büyükten küçüğe), eşitlikte daha basit ayar. "
             "= işaretli satırlar en yüksek F1'e eşit olarak sahiptir.\n",
             "| # | Ayar | Bant P | Bant R | Bant F1 | Şerit F1 |", "|---|---|---|---|---|---|"]
    lines += [f"| {int(r.ayar)} | {r.aciklama} | {r.bant_P:.3f} | {r.bant_R:.3f} | {r.bant_F1:.3f}"
              f"{' =' if round(r.bant_F1, 12) == best_f1 and n_tied > 1 else ''} | {r.serit_F1:.3f} |"
              for r in top.itertuples(index=False)]
    lines += [f"| — | son işleme yok (karşılaştırma) | {base['bant_P']:.3f} | {base['bant_R']:.3f} | "
              f"{base['bant_F1']:.3f} | {base['serit_F1']:.3f} |", "",
              f"- {NOTE_VAL}", "- Izgara ve seçim kuralı koşudan önce sabitlendi (betiğin başındaki açıklama).",
              "- Yöntem: U-Net şerit + U-Net bant (b), şeritler ve bantlar son işlenmiş maskeden. Etiketler Deney 2/6 "
              f"kurallarıyla; tolerans config evaluate.tolerance_px. Hata veren görüntü: {errors}.",
              f"- Kaynak: {SOURCE}.", *[f"- {e}" for e in extra]]
    path = folder / "ozet.md"
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def rewrite(folder: Path) -> int:
    """secim.json reason and ozet.md again from the saved izgara.csv (no new run; the choice must not change)."""
    files = [folder / n for n in ("izgara.csv", "secim.json")]
    if not all(f.is_file() for f in files):
        print(f"Kayıtlı seçim yok ({folder}).")
        return 1
    table = pd.read_csv(files[0], encoding="utf-8-sig")
    result = json.loads(files[1].read_text(encoding="utf-8"))
    chosen, reason = choose(table)
    if chosen.as_dict() != result["secilen"]:
        print("Kayıtlı seçim ile yeniden hesaplanan seçim farklı; dosyalar değiştirilmedi.")
        return 1
    note = (f"Gerekçe metni ve bu özet {datetime.now().date().isoformat()} tarihinde kayıtlı izgara.csv'den yeniden "
            f"yazıldı (koşu {result['kod']}; koşu tekrarlanmadı, seçim değişmedi).")
    result.update(gerekce=reason, yeniden_yazim=note)
    files[1].write_text(json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8")
    write_summary(folder, table, chosen, reason, result["model"], result["kod"], result["n_goruntu"],
                  result["hata_sayisi"], [note])
    with (folder / "kosular.log").open("a", encoding="utf-8") as log:
        log.write(f"{datetime.now().isoformat(timespec='seconds')}\tyeniden yazım: secim.json gerekçesi ve ozet.md "
                  f"kayıtlı izgara.csv'den (koşu {result['kod']}; yeni koşu yok)\n")
    print(reason)
    return 0


def run(root: Path, folder: Path, cfg: ImageConfig, prob_fn: Prob, threshold: float, model: dict,
        limit: int | None = None) -> dict | None:
    cfg = experiment_config(cfg)
    pairs = val_pairs(root)[:limit] if limit else val_pairs(root)
    if not pairs:
        waiting(folder, "U-Net son işleme ayar seçimi", f"Val görüntüsü bulunamadı ({root}).")
        return None
    state = code_state()
    t0 = time.perf_counter()
    per, table = evaluate_grid(pairs, root, cfg, prob_fn, threshold, grid())
    chosen, reason = choose(table)
    write_csv(per, folder / "per_image.csv", DATA_LABEL)
    write_csv(table, folder / "izgara.csv", DATA_LABEL)
    base = table[(table["min_area_px"] == 0) & (~table["split"].astype(bool))].iloc[0]
    best = table.loc[table["bant_F1"].idxmax()]
    sel = table[[PostSettings.from_dict(r) == chosen for r in table.to_dict("records")]].iloc[0]
    result = {"secilen": chosen.as_dict(), "secilen_aciklama": chosen.label(), "gerekce": reason,
              "val_bant_F1_secilen": float(sel["bant_F1"]), "val_bant_F1_son_islemesiz": float(base["bant_F1"]),
              "val_bant_F1_en_iyi": float(best["bant_F1"]), "n_goruntu": len(pairs),
              "hata_sayisi": int((per[per["ayar"] == 0]["hata"] != "").sum()), "model": model, "kod": state,
              "tarih": datetime.now().isoformat(timespec="seconds"), "kural": f"en yüksek val bant F1; son işlemesizden "
              f"< {MIN_GAIN} iyi ise son işleme yok; eşitlikte daha basit ayar", "sinirli_kosu": limit}
    (folder / "secim.json").write_text(json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8")
    write_summary(folder, table, chosen, reason, model, state, len(pairs), result["hata_sayisi"])
    write_params(folder, "U-Net son işleme ayar seçimi (val)", {
        "kod": state, "model": model, "veri_koku": str(root), "n_goruntu": len(pairs), "izgara_boyu": len(table),
        "tolerans_px": cfg.tolerance_px, "unet": {"girdi": cfg.unet.input, "tta": cfg.unet.tta},
        "toplam_sure_s": round(time.perf_counter() - t0, 1), "sinirli_kosu": limit}, DATA_LABEL, notes=[NOTE_VAL])
    with (folder / "kosular.log").open("a", encoding="utf-8") as log:
        log.write(f"{datetime.now().isoformat(timespec='seconds')}\t{state}\tmodel={model['dosya']} "
                  f"sha={model['sha256'][:16]}\tn={len(pairs)}\tsecilen={chosen.label()}\n")
    return result


def main(argv: list[str] | None = None) -> int:
    p = parser("U-Net maskesi son işleme ayarını GelGenie val görüntülerinde seç")
    p.add_argument("--data", type=Path, default=DEFAULT_DATA, help="açılmış GelGenie klasörü")
    p.add_argument("--model", type=Path, default=None, help="U-Net ağırlık dosyası (varsayılan config unet.model_file)")
    p.add_argument("--cache", type=Path, default=DEFAULT_CACHE, help="olasılık haritası önbelleği (repo dışı)")
    p.add_argument("--limit", type=int, default=None, help="yalnız ilk N görüntü (test için)")
    p.add_argument("--yeniden-yaz", action="store_true", help="yeni koşu yok: kayıtlı izgara.csv'den gerekçe + ozet.md")
    args = p.parse_args(argv)
    cfg = load_image_config()
    model_file = args.model or ROOT / cfg.unet.model_file
    model_file = model_file if model_file.is_absolute() else ROOT / model_file
    folder = Path(args.out) if args.out else RESULTS / NAME / model_file.stem
    if args.yeniden_yaz:
        return rewrite(folder)
    folder.mkdir(parents=True, exist_ok=True)
    try:
        predictor = ProbPredictor(model_file, args.cache)
    except FileNotFoundError as exc:
        waiting(folder, "U-Net son işleme ayar seçimi", str(exc))
        return 1
    model = {"dosya": model_file.relative_to(ROOT).as_posix() if model_file.is_relative_to(ROOT) else str(model_file),
             "sha256": predictor.sha256}
    result = run(args.data, folder, cfg, predictor, predictor.threshold, model, args.limit)
    if result is not None:
        print(json.dumps({k: result[k] for k in ("secilen_aciklama", "gerekce", "val_bant_F1_secilen",
                                                  "val_bant_F1_son_islemesiz")}, ensure_ascii=False, indent=1))
    return 0


__all__ = ["choose", "grid", "ordered", "rewrite", "run", "val_pairs", "evaluate_grid", "file_sha256"]

if __name__ == "__main__":
    raise SystemExit(main())
