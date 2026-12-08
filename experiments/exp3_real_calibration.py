"""Deney 3 (gerçek) — ladder calibration on real GelGenie gels, ladder-vs-ladder.

GelGenie quantitation_ladder_gels have a ladder in every well (paper: NEB N0550
and Thermo 10787018; the file name says which). On one image per vendor:
calibrate with one detected lane, then measure ANOTHER ladder lane of the same
gel as an "unknown sample" and compare predicted bp with the known ladder bp.

Rules (fixed before the run; this is the TEST set, so nothing is tuned here):
* Image choice: the lowest-numbered image of each vendor (0_Thermo, 13_NEB).
* Module 04 defaults (config/image.yaml), automatic lanes and bands.
* Calibration lane = leftmost lane whose band count equals the ladder's band
  count; unknown lane = the next such lane. Bands are paired with ladder sizes
  top-down ONLY when the counts agree (no silent mapping). If fewer than two
  lanes qualify, the image is reported with its per-lane band counts and no
  error figures.
* Linear log10(bp)–y fit (the app default) is the PRIMARY result. The app's
  2nd-degree option is reported as a SECONDARY analysis, added after the linear
  result was seen (labelled so; not a tuned choice). Bands of the unknown lane outside
  the calibrated y range get no bp and are counted, not scored.
Every run is appended to results/exp2_gelgenie/test_kumesi_kosulari.log.

    python -m experiments.exp3_real_calibration
"""

from __future__ import annotations

import sys
from datetime import datetime
from pathlib import Path

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from digesttwin.exceptions import CalibrationError  # noqa: E402
from digesttwin.gel.ladders import Ladder, load_ladders  # noqa: E402
from digesttwin.image.analysis import band_saturated  # noqa: E402
from digesttwin.image.bands import detect_bands  # noqa: E402
from digesttwin.image.calibration import auto_pairs, fit_calibration  # noqa: E402
from digesttwin.image.lanes import detect_lanes  # noqa: E402
from digesttwin.image.loader import load_image  # noqa: E402
from digesttwin.image.preprocess import preprocess  # noqa: E402
from digesttwin.image.settings import ImageConfig, load_image_config  # noqa: E402
from experiments.common import ROOT, out_dir, parser, save_fig, style, waiting, write_csv, write_params  # noqa: E402
from experiments.exp2_gelgenie import code_state  # noqa: E402
from scripts.import_gelgenie import GELGENIE_DIR, SOURCE  # noqa: E402

NAME = "exp3_real"
LABEL = "gerçek veri (GelGenie, CC BY 4.0)"
SET_DIR = GELGENIE_DIR / "quantitation_ladder_gels"
IMAGES = {"0_Thermo.tif": "Invitrogen (Thermo Fisher) 1 Kb Plus DNA Ladder (10787018)",
          "13_NEB.tif": "NEB Quick-Load Purple 1 kb Plus DNA Ladder (N0550)"}
MODELS = {1: "doğrusal (birincil)", 2: "2. derece (ikincil, sonradan eklendi)"}
TEST_LOG = ROOT / "results" / "exp2_gelgenie" / "test_kumesi_kosulari.log"


def find_image(name: str) -> Path | None:
    hits = sorted(SET_DIR.glob(f"*images/{name}"))
    return hits[0] if hits else None


def measure_image(path: Path, ladder: Ladder, cfg: ImageConfig, degree: int = 1) -> tuple[dict, list[dict], dict | None]:
    """(summary row, per-band rows of the unknown lane, plot data or None)."""
    image = load_image(path.read_bytes(), path.name, cfg.limits)
    processed = preprocess(image.gray, cfg.preprocess)
    lanes = list(detect_lanes(processed.image, cfg.lanes).lanes)
    bands = detect_bands(processed.image, lanes, cfg.bands)
    per_lane = [sorted((b for b in bands if b.lane == i), key=lambda b: b.y) for i in range(len(lanes))]
    counts = [len(x) for x in per_lane]
    n = len(ladder.bands_bp)
    ok = [i for i, c in enumerate(counts) if c == n]
    row = {"goruntu": path.name, "model": MODELS[degree], "merdiven": ladder.name, "merdiven_bant_sayisi": n, "serit_sayisi": len(lanes),
           "serit_bant_sayilari": ";".join(map(str, counts)), "uygun_serit_sayisi": len(ok),
           "ters_cevrildi": processed.inverted}
    if len(ok) < 2:
        row.update(durum="eşleme yapılmadı",
                   neden=f"bant sayısı merdivenle ({n}) eşleşen şerit {len(ok)} tane; en az 2 gerekir "
                         "(kalibrasyon + bilinmeyen). Üstteki büyük bantlar birleşmiş veya bant kaçmış olabilir.")
        return row, [], None
    cal_i, unk_i = ok[0], ok[1]
    try:
        cal = fit_calibration(auto_pairs([b.y for b in per_lane[cal_i]], ladder.bands_bp), degree,
                              cfg.min_points_linear, cfg.min_points_quadratic, ladder.name)
    except CalibrationError as exc:
        row.update(durum="kalibrasyon başarısız", neden=str(exc))
        return row, [], None
    truth = sorted(ladder.bands_bp, reverse=True)  # top-down, counts agree
    band_rows, errs, pred_log, true_log = [], [], [], []
    for b, t in zip(per_lane[unk_i], truth):
        bp, status = cal.predict(b.y)
        err = None if bp is None else (bp - t) / t * 100.0
        if err is not None:
            errs.append(err)
            pred_log.append(np.log10(bp))
            true_log.append(np.log10(t))
        band_rows.append({"goruntu": path.name, "model": MODELS[degree], "y_px": round(b.y, 2), "gercek_bp": t,
                          "tahmini_bp": None if bp is None else round(bp, 1), "hata_yuzde": None if err is None else round(err, 2),
                          "kalibrasyon_durumu": status, "doygun": band_saturated(processed, lanes[unk_i], b)})
    abs_err = np.abs(errs)
    pl, tl = np.array(pred_log), np.array(true_log)
    r2_unknown = 1 - float(np.sum((tl - pl) ** 2)) / float(np.sum((tl - tl.mean()) ** 2)) if len(tl) > 1 else None
    row.update(durum="ölçüldü", neden="", kalibrasyon_seridi=cal_i + 1, bilinmeyen_serit=unk_i + 1,
               kalibrasyon_R2=round(cal.r2, 5), kalibrasyon_LOO_ort_yuzde=round(cal.loo_mean_pct, 2),
               kalibrasyon_araligi_bp=f"{cal.bp_range[0]}–{cal.bp_range[1]}",
               kalibrasyon_araligi_y_px=f"{cal.y_range[0]:.1f}–{cal.y_range[1]:.1f}",
               olculen_bant=len(errs), kalibrasyon_disi=len(band_rows) - len(errs),
               hata_ort_mutlak_yuzde=round(float(abs_err.mean()), 2), hata_medyan_mutlak_yuzde=round(float(np.median(abs_err)), 2),
               hata_maks_mutlak_yuzde=round(float(abs_err.max()), 2), bilinmeyen_log_R2=None if r2_unknown is None else round(r2_unknown, 5),
               doygun_bant_bilinmeyen=sum(r["doygun"] for r in band_rows))
    plot = {"true": [r["gercek_bp"] for r in band_rows if r["tahmini_bp"] is not None],
            "pred": [r["tahmini_bp"] for r in band_rows if r["tahmini_bp"] is not None]}
    return row, band_rows, plot


def main(argv: list[str] | None = None) -> int:
    args = parser(__doc__.splitlines()[0]).parse_args(argv)
    folder = out_dir(args, NAME)
    cfg = load_image_config()
    ladders = load_ladders()
    pairs = [(find_image(name), ladders.get(lad)) for name, lad in IMAGES.items()]
    missing = [name for (path, lad), name in zip(pairs, IMAGES) if path is None or lad is None]
    if missing:
        for stale in ("summary.csv", "bands.csv", "fig_pred_vs_true.png"):
            (folder / stale).unlink(missing_ok=True)
        waiting(folder, "Deney 3 (gerçek) — merdivenle kalibrasyon",
                f"Görüntü veya merdiven kaydı yok: {', '.join(missing)} (data/gels/gelgenie/, config/ladders.yaml).")
        return 0
    (folder / "DURUM.md").unlink(missing_ok=True)
    style()
    rows, bands, plots = [], [], {}
    for degree in MODELS:
        for path, ladder in pairs:
            row, band_rows, plot = measure_image(path, ladder, cfg, degree)
            rows.append(row)
            bands += band_rows
            if plot:
                plots[f"{path.name}, {MODELS[degree].split(' (')[0]}"] = plot
    summary = pd.DataFrame(rows)
    write_csv(summary, folder / "summary.csv", LABEL)
    if bands:
        write_csv(pd.DataFrame(bands), folder / "bands.csv", LABEL)
    else:
        (folder / "bands.csv").unlink(missing_ok=True)
    if plots:
        fig, ax = plt.subplots(figsize=(4.0, 3.6))
        for name, p in plots.items():
            ax.scatter(p["true"], p["pred"], s=14, label=name)
        lo, hi = 80, 20000
        ax.plot([lo, hi], [lo, hi], color="grey", lw=0.8, ls="--")
        ax.set(xscale="log", yscale="log", xlabel="gerçek merdiven bp", ylabel="tahmini bp (başka şeritle kalibre)",
               title="Deney 3 (gerçek): merdivene karşı merdiven")
        ax.legend(fontsize=6)
        fig.tight_layout()
        save_fig(fig, folder / "fig_pred_vs_true.png", LABEL)
    state = code_state()
    TEST_LOG.parent.mkdir(parents=True, exist_ok=True)
    with TEST_LOG.open("a", encoding="utf-8") as f:
        f.write(f"{datetime.now().isoformat(timespec='seconds')}\texp3_real_kalibrasyon\t{state}\t"
                f"{', '.join(IMAGES)} (yalnız ölçüm, ayar yok)\n")
    write_params(folder, "Deney 3 (gerçek) — merdivenle kalibrasyon", {
        "kume": "quantitation_ladder_gels (TEST kümesi; ayar yapılmadı)", "goruntuler": IMAGES,
        "secim_kurali": "her üreticinin en küçük numaralı görüntüsü (sonuçlara bakmadan sabitlendi)",
        "serit_kurali": "bant sayısı merdivenle eşleşen en soldaki şerit = kalibrasyon, sonraki = bilinmeyen",
        "kalibrasyon": "birincil: doğrusal log10(bp)–y; ikincil (sonradan eklendi): 2. derece; üstten alta "
                       "otomatik eşleme yalnız sayılar eşitse",
        "ayarlar": "config/image.yaml varsayılanları", "kod_durumu": state, "kaynak": SOURCE}, LABEL,
        notes=["Merdivene karşı merdiven ölçümü: bilinmeyen örnek de bir merdivendir (en iyi durum); "
               "sindirim örneklerindeki başarıyı göstermez.",
               "Merdiven ürünü GelGenie makalesindeki bilgiden ve dosya adından (NEB/Thermo) çıkarıldı; "
               "görüntü başına ayrıca doğrulanmadı."])
    print(summary.to_string())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
