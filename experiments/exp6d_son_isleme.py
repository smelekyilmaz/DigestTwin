"""Deney 6d (gerçek veri) — Deney 6 plus d) U-Net + post-processing, on the same 75 images the U-Net never saw.

Images, labels, settings and metrics are exactly those of Deney 6 (experiments/exp6_unet_klasik.py). Methods:
  a) klasik, b) unet, c) ara  : as Deney 6 (recomputed; with the default model they must equal the saved
                                 results/exp6_unet_klasik/per_image.csv, which is checked and reported)
  d) son_isleme                : U-Net lanes + U-Net bands from the post-processed mask; the post-processing
                                 settings are read from the validation selection
                                 (results/unet_son_isleme/<model>/secim.json, experiments/unet_son_isleme_secimi.py)
                                 and must belong to the same weight file (SHA-256).
Statistics: as Deney 6 (per-image band F1, paired Wilcoxon, r_rb) for a–b, a–c, b–c, b–d, a–d in each subset;
Holm correction over all 15 tests (5 pairs x 3 rows).

    python -m experiments.exp6d_son_isleme                                  # models/digesttwin_unet_v2.pt
    python -m experiments.exp6d_son_isleme --model models/digesttwin_unet_v5.pt
"""

from __future__ import annotations

import json
import sys
import time
from datetime import datetime
from importlib import metadata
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
from digesttwin.image.unet_post import PostSettings, clean_mask  # noqa: E402
from experiments import exp6_unet_klasik as e6  # noqa: E402
from experiments.common import ROOT, RESULTS, parser, waiting, write_csv, write_params  # noqa: E402
from experiments.unet_common import DEFAULT_CACHE, ProbPredictor  # noqa: E402
from experiments.unet_son_isleme_secimi import NAME as SELECTION_NAME, NOTE_VAL  # noqa: E402
from scripts.import_gelgenie import MIN_AREA, SOURCE, Pair, make_label, read_mask  # noqa: E402

NAME = "exp6d_son_isleme"
METHODS = {**e6.METHODS, "son_isleme": "d) U-Net şerit + U-Net bant + son işleme"}
PAIRS = (*e6.PAIRS, ("unet", "son_isleme"), ("klasik", "son_isleme"))
PAIR_NAMES = {**e6.PAIR_NAMES, "son_isleme": "d"}
# Columns that must match the saved Deney 6 run (everything except times).
CHECK_COLUMNS = ("serit_bulunan", "bant_bulunan", "serit_TP", "serit_FP", "serit_FN", "bant_TP", "bant_FP", "bant_FN",
                 "dice_kesisim", "dice_tahmin", "dice_etiket", "hata")


class _Recorder:
    """Predict function for Deney 6's measure_image (mask) that keeps the last probability map and its time."""

    def __init__(self, prob_fn, threshold: float) -> None:
        self.prob_fn, self.threshold = prob_fn, threshold
        self.prob: np.ndarray | None = None
        self.seconds = 0.0

    def __call__(self, image: np.ndarray, tta: bool) -> np.ndarray:
        t0 = time.perf_counter()
        self.prob = self.prob_fn(image, tta)
        self.seconds = time.perf_counter() - t0
        return self.prob > self.threshold


def measure_d(subset: str, pair: Pair, root: Path, cfg: ImageConfig, prob: np.ndarray | None, threshold: float,
              t_net: float, post: PostSettings, base_row: dict) -> dict:
    """Row of method d for one image (prob from the same network call as b and c)."""
    label, _ = make_label(pair, MIN_AREA, root)
    n_band = sum(len(lane.bands) for lane in label.lanes)
    row = {**{k: base_row[k] for k in ("alt_kume", "veri_seti", "goruntu", "onceden_bakildi", "serit_etiket",
                                       "bant_etiket")},
           "yontem": "son_isleme", "yontem_adi": METHODS["son_isleme"], "serit_bulunan": 0, "bant_bulunan": 0,
           "sure_s": None, "dice": None, "dice_kesisim": None, "dice_tahmin": None, "dice_etiket": None, "hata": ""}
    if prob is None:
        return {**row, "hata": base_row["hata"] or "olasılık haritası yok", **e6._counts(None, n_band)}
    try:
        t0 = time.perf_counter()
        image = load_image(pair.image.read_bytes(), pair.image.name, cfg.limits)
        processed = preprocess(image.gray, cfg.preprocess)
        moved = transform_label(label, processed.to_processed)
        t_load = time.perf_counter() - t0
        t0 = time.perf_counter()
        mask = clean_mask(prob > threshold, post)
        lanes = list(lanes_from_mask(mask, cfg.lanes, cfg.unet).lanes)
        bands = bands_from_mask(mask, processed.image, lanes, cfg.bands, cfg.unet, processed.gel_region,
                                prob=prob, post=post)
        t_post = time.perf_counter() - t0
    except Exception as exc:  # noqa: BLE001 - per-image failure is reported
        return {**row, "hata": f"{type(exc).__name__}: {exc}", **e6._counts(None, n_band)}
    ev = evaluate(moved, lanes, bands, cfg.tolerance_px)
    row.update(serit_bulunan=len(lanes), bant_bulunan=len(bands), sure_s=t_load + t_net + t_post)
    truth = read_mask(pair.mask)
    if truth.shape == mask.shape and cfg.preprocess.crop is None and not cfg.preprocess.rotate_deg:
        inter, s_pred, s_true = int((mask & truth).sum()), int(mask.sum()), int(truth.sum())
        row.update(dice=2 * inter / (s_pred + s_true) if s_pred + s_true else None, dice_kesisim=inter,
                   dice_tahmin=s_pred, dice_etiket=s_true)
    else:
        row["hata"] = f"Dice yok: maske boyutu {truth.shape} ≠ {mask.shape} veya kırpma/döndürme var"
    return {**row, **e6._counts(ev, n_band)}


def compare_with_saved(per: pd.DataFrame, saved_file: Path, methods: tuple[str, ...]) -> tuple[bool | None, str]:
    """Do the recomputed a/b/c rows equal the saved Deney 6 rows (all columns except times)?"""
    if not saved_file.is_file():
        return None, f"kayıtlı Deney 6 sonucu yok ({saved_file.name}); karşılaştırılamadı"
    saved = pd.read_csv(saved_file, encoding="utf-8-sig").fillna({"hata": ""})
    key = ["alt_kume", "veri_seti", "goruntu", "yontem"]
    cols = [*key, *CHECK_COLUMNS]
    a = per[per["yontem"].isin(methods)][cols].sort_values(key).reset_index(drop=True)
    b = saved[saved["yontem"].isin(methods)][cols].sort_values(key).reset_index(drop=True)
    if len(a) != len(b) or not (a[key].astype(str).to_numpy() == b[key].astype(str).to_numpy()).all():
        return False, f"satırlar farklı ({len(a)} yeni / {len(b)} kayıtlı)"
    bad = []
    for c in CHECK_COLUMNS:
        x, y = a[c], b[c]
        if c == "hata":
            same = x.astype(str) == y.astype(str)
        else:
            x, y = pd.to_numeric(x, errors="coerce"), pd.to_numeric(y, errors="coerce")
            same = (x == y) | (x.isna() & y.isna())
        if not same.all():
            bad.append(f"{c} ({int((~same).sum())} satır)")
    names = "/".join(PAIR_NAMES[m] for m in methods)
    if bad:
        return False, f"{names} kayıtlı Deney 6'dan farklı: " + ", ".join(bad)
    return True, f"{names} satırları kayıtlı Deney 6 sonucu ile aynı ({len(a)} satır; süreler hariç)"


def load_selection(model_sha: str, path: Path) -> tuple[PostSettings, dict]:
    if not path.is_file():
        raise FileNotFoundError(f"Son işleme seçimi yok: {path}. Önce experiments.unet_son_isleme_secimi çalıştırılmalı.")
    sel = json.loads(path.read_text(encoding="utf-8"))
    if sel["model"]["sha256"] != model_sha:
        raise ValueError(f"Seçim başka bir model dosyası için yapılmış ({sel['model']['dosya']}); SHA-256 farklı.")
    if sel.get("sinirli_kosu") is not None:
        raise ValueError(f"Seçim sınırlı bir koşudan ({sel['sinirli_kosu']} görüntü); tam seçim gerekir.")
    return PostSettings.from_dict(sel["secilen"]), sel


def write_md(summary: pd.DataFrame, stats: pd.DataFrame, folder: Path, state: str, cfg: ImageConfig, post: PostSettings,
             sel: dict, model: dict, check: str, extra: list[str]) -> Path:
    lines = [f"### Deney 6d — Klasik / U-Net / U-Net + son işleme ({model['dosya']})\n",
             f"Veri: {e6.DATA_LABEL}. Kod: `{state}`. Ayarlar: `config/image.yaml` (değiştirilmedi); tolerans "
             f"{e6._f(cfg.tolerance_px, 0)} px; TTA {'açık' if cfg.unet.tta else 'kapalı'}; CPU. Model SHA-256: "
             f"`{model['sha256'][:16]}…`.\n",
             f"Son işleme (d): **{post.label()}** — val seçimi: {sel['gerekce']}.\n",
             "| Alt küme | Yöntem | n | Bant P | Bant R | Bant F1 | Şerit P | Şerit R | Şerit F1 | Dice (toplam / ort.) | Süre medyan (s) |",
             "|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in summary.itertuples(index=False):
        dice = "—" if r.yontem == "klasik" else f"{e6._f(r.dice_toplam)} / {e6._f(r.dice_ortalama)}"
        lines.append(f"| {r.alt_kume} | {r.yontem_adi} | {r.n_goruntu} | {e6._f(r.bant_P)} | {e6._f(r.bant_R)} | "
                     f"{e6._f(r.bant_F1)} | {e6._f(r.serit_P)} | {e6._f(r.serit_R)} | {e6._f(r.serit_F1)} | {dice} | "
                     f"{e6._f(r.sure_medyan_s, 1)} |")
    errors = int(summary[summary["alt_kume"] == e6.TOTAL]["hata_sayisi"].sum())
    notes = [
        "Görüntüler, etiketler, ayarlar ve ölçütler Deney 6 ile aynı (experiments/exp6_unet_klasik.py).",
        f"Tekrar kontrolü: {check}.",
        "d) b ile aynı ağ çıktısını kullanır; maske son işlenir (küçük lekeler silinir), şeritler ve bantlar bu "
        "maskeden bulunur, birbirine değen bantlar olasılık profilinin çukurundan bölünür (ayar varsa). Dice d) "
        "satırında son işlenmiş maske ile hesaplanır.",
        f"Son işleme ayarı yalnızca GelGenie val görüntülerinde (n = {sel['n_goruntu']}) koşudan önce sabitlenen "
        "ızgara ve kuralla seçildi; bu 75 görüntüye bakılmadı. " + NOTE_VAL,
        e6.NOTE_A, e6.NOTE_B, e6.NOTE_SIZE,
        f"'{e6.TOTAL_SENS}' satırı Deney 6'daki 8 görüntü çıkarılarak hesaplandı.",
        f"Hata veren görüntü-yöntem satırı: {errors} (per_image.csv 'hata' sütunu).", f"Kaynak: {SOURCE}.", *extra]
    lines += ["", *[f"- {n}" for n in notes], *e6.wilcoxon_md(stats)]
    path = folder / "ozet.md"
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def run(root: Path, folder: Path, cfg: ImageConfig, prob_fn, threshold: float, post: PostSettings, sel: dict,
        model: dict, saved_file: Path | None, limit: int | None = None) -> pd.DataFrame | None:
    cfg = e6.experiment_config(cfg)
    chosen = e6.select_pairs(root)[:limit] if limit else e6.select_pairs(root)
    if not chosen:
        waiting(folder, "Deney 6d — son işleme", f"Görüntü bulunamadı ({root}); --data ile GelGenie klasörünü verin.")
        return None
    state = e6.code_state()
    rows: list[dict] = []
    start = time.perf_counter()
    for i, (subset, pair) in enumerate(chosen, start=1):
        rec = _Recorder(prob_fn, threshold)
        abc = e6.measure_image(subset, pair, root, cfg, rec)
        rows += abc
        rows.append(measure_d(subset, pair, root, cfg, rec.prob, threshold, rec.seconds, post,
                              next(r for r in abc if r["yontem"] == "unet")))
        print(f"[{i}/{len(chosen)}] {pair.dataset}/{pair.image.name} ({time.perf_counter() - start:.0f} s)", flush=True)
    df = pd.DataFrame(rows)
    summary = e6.summarise(df, METHODS)
    if saved_file is None:
        ok, check = None, "yapılmadı (varsayılan modelden farklı model; a/b/c Deney 6 ile aynı olmak zorunda değil)"
        ok_a, check_a = compare_with_saved(df, RESULTS / e6.NAME / "per_image.csv", ("klasik",)) if limit is None \
            else (None, "")
        if ok_a is not None:
            check += f"; {check_a}"
    elif limit is not None:
        ok, check = None, "yapılmadı (sınırlı koşu)"
    else:
        ok, check = compare_with_saved(df, saved_file, ("klasik", "unet", "ara"))
    stats = e6.wilcoxon_table(df, PAIRS, PAIR_NAMES)
    write_csv(df, folder / "per_image.csv", e6.DATA_LABEL)
    write_csv(summary, folder / "summary.csv", e6.DATA_LABEL)
    write_csv(stats, folder / "wilcoxon.csv", e6.DATA_LABEL)
    extra = [] if limit is None else [f"Sınırlı koşu: ilk {limit} görüntü (test amaçlı; makale sonucu değil)."]
    write_md(summary, stats, folder, state, cfg, post, sel, model, check, extra)
    try:
        torch_version = metadata.version("torch")
    except metadata.PackageNotFoundError:
        torch_version = None
    write_params(folder, "Deney 6d — klasik / U-Net / U-Net + son işleme", {
        "kod": state, "model": model, "son_isleme": post.as_dict(), "son_isleme_secimi": sel.get("_dosya"),
        "veri_koku": str(root), "n_goruntu": len(chosen), "yontemler": METHODS, "tolerans_px": cfg.tolerance_px,
        "goruntu_ayarlari": "config/image.yaml (değiştirilmedi)", "dosya_boyutu_siniri": "uygulanmadı (yalnız deney)",
        "piksel_siniri": cfg.limits.max_pixels, "unet": {"girdi": cfg.unet.input, "tta": cfg.unet.tta},
        "torch": torch_version, "tekrar_kontrolu": {"sonuc": ok, "aciklama": check},
        "toplam_sure_s": round(time.perf_counter() - start, 1), "sinirli_kosu": limit},
        e6.DATA_LABEL, notes=[NOTE_VAL, e6.NOTE_A, e6.NOTE_B, e6.NOTE_SIZE, *extra])
    with (folder / "kosular.log").open("a", encoding="utf-8") as log:
        log.write(f"{datetime.now().isoformat(timespec='seconds')}\t{state}\tmodel={model['dosya']} "
                  f"sha={model['sha256'][:16]}\tson_isleme={post.label()}\tn={len(chosen)}"
                  f"{'' if limit is None else f' (sınırlı: {limit})'}\ttekrar={ok}\n")
    print(f"Tekrar kontrolü: {check}")
    return summary


def main(argv: list[str] | None = None) -> int:
    p = parser("Deney 6d: Deney 6 + U-Net son işleme (d), U-Net'in görmediği GelGenie görüntülerinde")
    p.add_argument("--data", type=Path, default=e6.DEFAULT_DATA, help="açılmış GelGenie klasörü")
    p.add_argument("--model", type=Path, default=None, help="U-Net ağırlık dosyası (varsayılan config unet.model_file)")
    p.add_argument("--secim", type=Path, default=None, help="secim.json (varsayılan results/unet_son_isleme/<model>/)")
    p.add_argument("--cache", type=Path, default=DEFAULT_CACHE, help="olasılık haritası önbelleği (repo dışı)")
    p.add_argument("--limit", type=int, default=None, help="yalnız ilk N görüntü (test için)")
    args = p.parse_args(argv)
    cfg = load_image_config()
    default_model = (ROOT / cfg.unet.model_file).resolve()
    model_file = args.model or default_model
    model_file = (model_file if model_file.is_absolute() else ROOT / model_file).resolve()
    folder = Path(args.out) if args.out else RESULTS / NAME / model_file.stem
    folder.mkdir(parents=True, exist_ok=True)
    try:
        predictor = ProbPredictor(model_file, args.cache)
        sel_file = args.secim or RESULTS / SELECTION_NAME / model_file.stem / "secim.json"
        post, sel = load_selection(predictor.sha256, sel_file)
    except (FileNotFoundError, ValueError) as exc:
        waiting(folder, "Deney 6d — son işleme", str(exc))
        print(exc)
        return 1
    sel["_dosya"] = sel_file.relative_to(ROOT).as_posix() if sel_file.resolve().is_relative_to(ROOT) else str(sel_file)
    model = {"dosya": model_file.relative_to(ROOT).as_posix() if model_file.is_relative_to(ROOT) else str(model_file),
             "sha256": predictor.sha256}
    saved = RESULTS / e6.NAME / "per_image.csv" if model_file == default_model else None
    summary = run(args.data, folder, cfg, predictor, predictor.threshold, post, sel, model, saved, args.limit)
    if summary is not None:
        print(summary[["alt_kume", "yontem", "bant_F1", "serit_F1", "dice_toplam", "sure_medyan_s"]].to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
