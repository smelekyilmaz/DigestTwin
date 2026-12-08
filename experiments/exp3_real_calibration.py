"""Deney 3 (gerçek) — ladder calibration on real GelGenie gels, ladder-vs-ladder.

GelGenie quantitation_ladder_gels have a ladder in every well (paper: NEB N0550
and Thermo 10787018; the file name says which). Calibrate with one ladder lane,
then measure ANOTHER ladder lane of the same gel as an "unknown sample" and
compare predicted bp with the known ladder bp. This is the TEST set: nothing is
tuned here, every run is appended to results/exp2_gelgenie/test_kumesi_kosulari.log.

Two stages, reported in separate rows:
* "ön deneme" (2026-12-08, first run): 0_Thermo and 13_NEB (lowest-numbered
  image of each vendor), own band detection, linear (primary) and 2nd degree
  (secondary, added after the linear result was seen).
* "değerlendirme" (rules fixed before the run): ALL other images of the set,
  four methods (local interpolation, linear, 2nd degree and, added on
  2026-12-08, the local reciprocal relation of Southern), two levels:
  a) band positions from the GelGenie mask (method error, no detection error),
  b) our own lane and band detection (end to end).

Rules shared by both stages:
* Module 04 defaults (config/image.yaml) for detection.
* Calibration lane = leftmost lane whose band count equals the ladder's band
  count; unknown lane = the next such lane. Bands are paired with ladder sizes
  top-down ONLY when the counts agree (no silent mapping); otherwise the image
  is "eşleme yapılamadı" with the reason.
* No extrapolation: bands of the unknown lane outside the calibrated y range get
  no bp and are counted ("kalibrasyon dışı"), not scored.

    python -m experiments.exp3_real_calibration
"""

from __future__ import annotations

import re
import sys
from collections import Counter
from datetime import datetime
from pathlib import Path

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from digesttwin.exceptions import CalibrationError, DigestTwinError  # noqa: E402
from digesttwin.gel.ladders import Ladder, load_ladders  # noqa: E402
from digesttwin.image.analysis import band_saturated  # noqa: E402
from digesttwin.image.bands import detect_bands  # noqa: E402
from digesttwin.image.calibration import (  # noqa: E402
    METHOD_LABELS,
    METHOD_LINEAR,
    METHOD_LOCAL,
    METHOD_QUADRATIC,
    METHOD_SOUTHERN,
    SOUTHERN_NOTE,
    STATUS_FAIL,
    auto_pairs,
    fit_method,
)
from digesttwin.image.labels import parse_label  # noqa: E402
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
LABEL_DIR = GELGENIE_DIR / "labels" / "quantitation_ladder_gels"
LADDER_BY_VENDOR = {"Thermo": "Invitrogen (Thermo Fisher) 1 Kb Plus DNA Ladder (10787018)",
                    "NEB": "NEB Quick-Load Purple 1 kb Plus DNA Ladder (N0550)"}
PILOT_IMAGES = ("0_Thermo.tif", "13_NEB.tif")
PILOT = "ön deneme"
EVAL = "değerlendirme"
LEVEL_MASK = "a) maske konumları"
LEVEL_DETECT = "b) uçtan uca (bizim tespit)"
PILOT_METHODS = {METHOD_LINEAR: "doğrusal (birincil)", METHOD_QUADRATIC: "2. derece (ikincil, sonradan eklendi)"}
EVAL_METHODS = {m: METHOD_LABELS[m] for m in (METHOD_LOCAL, METHOD_LINEAR, METHOD_QUADRATIC, METHOD_SOUTHERN)}
REASON_COUNT = "bant sayısı merdivenle eşleşen şerit 2'den az"
TEST_LOG = ROOT / "results" / "exp2_gelgenie" / "test_kumesi_kosulari.log"


def vendor(name: str) -> str | None:
    return next((v for v in LADDER_BY_VENDOR if v in name), None)


def all_images() -> list[Path]:
    paths = [p for p in SET_DIR.glob("*images/*.tif") if vendor(p.name)]
    return sorted(paths, key=lambda p: int(re.match(r"\d+", p.name).group()) if re.match(r"\d+", p.name) else 10**9)


def find_image(name: str) -> Path | None:
    return next((p for p in all_images() if p.name == name), None)


def mask_lanes(image: Path) -> list[list[float]] | None:
    """Band y positions per lane (left to right) from the GelGenie mask label, or None without a label."""
    hits = sorted(LABEL_DIR.glob(f"*/{image.stem}.yaml"))
    if not hits:
        return None
    label = parse_label(hits[0].read_text(encoding="utf-8"))
    return [sorted(b.y for b in lane.bands) for lane in sorted(label.lanes, key=lambda lane: lane.x0)]


def detected_lanes(image: Path, cfg: ImageConfig) -> tuple[list[list[float]], list[list[bool]]]:
    """Band y positions per detected lane (left to right) and their saturation flags."""
    img = load_image(image.read_bytes(), image.name, cfg.limits)
    processed = preprocess(img.gray, cfg.preprocess)
    lanes = list(detect_lanes(processed.image, cfg.lanes).lanes)
    bands = detect_bands(processed.image, lanes, cfg.bands, processed.gel_region)
    ys, sat = [], []
    for i, lane in enumerate(lanes):
        own = sorted((b for b in bands if b.lane == i), key=lambda b: b.y)
        ys.append([b.y for b in own])
        sat.append([band_saturated(processed, lane, b) for b in own])
    return ys, sat


def measure(name: str, per_lane: list[list[float]], ladder: Ladder, method: str, cfg: ImageConfig,
            saturated: list[list[bool]] | None = None) -> tuple[dict, list[dict]]:
    """Calibrate on one ladder lane, predict another. (per-image row, per-band rows of the unknown lane)."""
    counts = [len(x) for x in per_lane]
    n = len(ladder.bands_bp)
    ok = [i for i, c in enumerate(counts) if c == n]
    row = {"goruntu": name, "merdiven": ladder.name, "merdiven_bant_sayisi": n, "serit_sayisi": len(per_lane),
           "serit_bant_sayilari": ";".join(map(str, counts)), "uygun_serit_sayisi": len(ok)}
    if len(ok) < 2:
        row.update(durum="eşleme yapılamadı", neden=f"{REASON_COUNT} ({len(ok)}; merdivende {n} bant)")
        return row, []
    cal_i, unk_i = ok[0], ok[1]
    try:
        cal = fit_method(auto_pairs(per_lane[cal_i], ladder.bands_bp), method, cfg.min_points_linear,
                         cfg.min_points_quadratic, ladder.name)
    except CalibrationError as exc:
        row.update(durum="eşleme yapılamadı", neden=f"kalibrasyon başarısız: {exc}")
        return row, []
    truth = sorted(ladder.bands_bp, reverse=True)  # top-down, counts agree
    band_rows, errs = [], []
    for k, (y, t) in enumerate(zip(per_lane[unk_i], truth)):
        bp, status = cal.predict(y)
        err = None if bp is None else (bp - t) / t * 100.0
        if err is not None:
            errs.append(err)
        band_rows.append({"goruntu": name, "y_px": round(y, 2), "gercek_bp": t,
                          "tahmini_bp": None if bp is None else round(bp, 1),
                          "hata_yuzde": None if err is None else round(err, 2), "kalibrasyon_durumu": status,
                          "doygun": None if saturated is None else saturated[unk_i][k]})
    abs_err = np.abs(errs)
    fit_failed = sum(str(b["kalibrasyon_durumu"]).startswith(STATUS_FAIL) for b in band_rows)
    row.update(durum="ölçüldü", neden="", kalibrasyon_seridi=cal_i + 1, bilinmeyen_serit=unk_i + 1,
               kalibrasyon_R2=None if cal.r2 is None else round(cal.r2, 5),
               kalibrasyon_LOO_ort_yuzde=round(cal.loo_mean_pct, 2),
               kalibrasyon_araligi_bp=f"{cal.bp_range[0]}–{cal.bp_range[1]}",
               kalibrasyon_LOO_tahmin_yok=cal.loo_failed,
               olculen_bant=len(errs), kalibrasyon_disi=len(band_rows) - len(errs) - fit_failed, uyum_basarisiz=fit_failed,
               hata_ort_mutlak_yuzde=round(float(abs_err.mean()), 2) if len(errs) else None,
               hata_medyan_mutlak_yuzde=round(float(np.median(abs_err)), 2) if len(errs) else None,
               hata_maks_mutlak_yuzde=round(float(abs_err.max()), 2) if len(errs) else None)
    return row, band_rows


def aggregate(per_image: pd.DataFrame, bands: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for (stage, level, method), g in per_image.groupby(["asama", "seviye", "yontem"], sort=False):
        done = g[g["durum"] == "ölçüldü"]
        failed = g[g["durum"] != "ölçüldü"]
        reasons = Counter(str(r).split(" (")[0] for r in failed["neden"])
        b = bands[(bands["asama"] == stage) & (bands["seviye"] == level) & (bands["yontem"] == method)] if len(bands) else bands
        err = b["hata_yuzde"].dropna().abs() if len(b) else pd.Series(dtype=float)
        rows.append({"asama": stage, "seviye": level, "yontem": method, "n_goruntu": len(g), "n_olculen": len(done),
                     "n_eslenemeyen": len(failed), "eslenemeyen_nedenleri": "; ".join(f"{k}: {v}" for k, v in reasons.items()),
                     "n_bant": int(len(err)),
                     "kalibrasyon_disi_bant": int((b["kalibrasyon_durumu"] == "kalibrasyon dışı").sum()) if len(b) else 0,
                     "uyum_basarisiz_bant": int(b["kalibrasyon_durumu"].astype(str).str.startswith(STATUS_FAIL).sum())
                     if len(b) else 0,
                     "hata_ort_mutlak_yuzde": round(float(err.mean()), 2) if len(err) else None,
                     "hata_medyan_mutlak_yuzde": round(float(err.median()), 2) if len(err) else None,
                     "hata_maks_mutlak_yuzde": round(float(err.max()), 2) if len(err) else None,
                     "goruntu_medyanlarinin_medyani": round(float(done["hata_medyan_mutlak_yuzde"].median()), 2) if len(done) else None})
    return pd.DataFrame(rows)


def run_stage(stage: str, images: list[Path], methods: dict[str, str], levels: tuple[str, ...],
              ladders, cfg: ImageConfig) -> tuple[list[dict], list[dict]]:
    image_rows, band_rows = [], []
    for path in images:
        ladder = ladders.get(LADDER_BY_VENDOR[vendor(path.name)])
        sources: dict[str, tuple[list[list[float]] | None, list[list[bool]] | None, str]] = {}
        if LEVEL_MASK in levels:
            sources[LEVEL_MASK] = (mask_lanes(path), None, "etiket (maske) dosyası yok")
        if LEVEL_DETECT in levels:
            try:
                ys, sat = detected_lanes(path, cfg)
                sources[LEVEL_DETECT] = (ys, sat, "")
            except DigestTwinError as exc:
                sources[LEVEL_DETECT] = (None, None, f"görüntü işlenemedi: {exc}")
        for level, (per_lane, sat, why) in sources.items():
            for method, method_label in methods.items():
                tag = {"asama": stage, "seviye": level, "yontem": method_label}
                if per_lane is None:
                    image_rows.append({**tag, "goruntu": path.name, "merdiven": ladder.name, "durum": "eşleme yapılamadı", "neden": why})
                    continue
                row, bands = measure(path.name, per_lane, ladder, method, cfg, sat)
                image_rows.append({**tag, **row})
                band_rows += [{**tag, **b} for b in bands]
    return image_rows, band_rows


def figure(bands: pd.DataFrame, folder: Path) -> None:
    ev = bands[(bands["asama"] == EVAL) & bands["hata_yuzde"].notna()]
    if ev.empty:
        return
    fig, axes = plt.subplots(1, 2, figsize=(8.0, 3.2), sharey=True)
    for ax, level in zip(axes, (LEVEL_MASK, LEVEL_DETECT)):
        data = [ev[(ev["seviye"] == level) & (ev["yontem"] == m)]["hata_yuzde"].abs().to_numpy() for m in EVAL_METHODS.values()]
        if any(len(d) for d in data):
            ax.boxplot([d if len(d) else [np.nan] for d in data], showfliers=True, flierprops={"markersize": 2})
        ax.set_xticks(range(1, len(EVAL_METHODS) + 1), ["yerel interp.", "doğrusal", "2. derece", "Southern"],
                      fontsize=7)
        ax.set_title(level, fontsize=8)
        ax.set_yscale("log")
    axes[0].set_ylabel("|% bp hatası| (bant başına, log)")
    fig.suptitle("Deney 3 (gerçek, değerlendirme): merdivene karşı merdiven", fontsize=9)
    fig.tight_layout()
    save_fig(fig, folder / "fig_eval_errors.png", LABEL)


def pilot_figure(bands: pd.DataFrame, folder: Path) -> None:
    pb = bands[(bands["asama"] == PILOT) & bands["tahmini_bp"].notna()]
    if pb.empty:
        return
    fig, ax = plt.subplots(figsize=(4.0, 3.6))
    for (name, method), g in pb.groupby(["goruntu", "yontem"], sort=False):
        ax.scatter(g["gercek_bp"], g["tahmini_bp"], s=14, label=f"{name}, {method.split(' (')[0]}")
    ax.plot([80, 20000], [80, 20000], color="grey", lw=0.8, ls="--")
    ax.set(xscale="log", yscale="log", xlabel="gerçek merdiven bp", ylabel="tahmini bp (başka şeritle kalibre)",
           title="Deney 3 (gerçek, ön deneme): merdivene karşı merdiven")
    ax.legend(fontsize=6)
    fig.tight_layout()
    save_fig(fig, folder / "fig_pred_vs_true.png", LABEL)


def main(argv: list[str] | None = None) -> int:
    args = parser(__doc__.splitlines()[0]).parse_args(argv)
    folder = out_dir(args, NAME)
    cfg = load_image_config()
    ladders = load_ladders()
    images = all_images()
    pilot = [find_image(n) for n in PILOT_IMAGES]
    missing_ladders = [v for v, name in LADDER_BY_VENDOR.items() if ladders.get(name) is None]
    if not images or any(p is None for p in pilot) or missing_ladders:
        for stale in ("summary.csv", "per_image.csv", "bands.csv", "fig_pred_vs_true.png", "fig_eval_errors.png"):
            (folder / stale).unlink(missing_ok=True)
        waiting(folder, "Deney 3 (gerçek) — merdivenle kalibrasyon",
                "GelGenie quantitation_ladder_gels görüntüleri (data/gels/gelgenie/) veya config/ladders.yaml "
                f"kayıtları yok{' (' + ', '.join(missing_ladders) + ')' if missing_ladders else ''}.")
        return 0
    (folder / "DURUM.md").unlink(missing_ok=True)
    style()
    eval_images = [p for p in images if p.name not in PILOT_IMAGES]
    r1, b1 = run_stage(PILOT, pilot, PILOT_METHODS, (LEVEL_DETECT,), ladders, cfg)
    r2, b2 = run_stage(EVAL, eval_images, EVAL_METHODS, (LEVEL_MASK, LEVEL_DETECT), ladders, cfg)
    per_image, bands = pd.DataFrame(r1 + r2), pd.DataFrame(b1 + b2)
    summary = aggregate(per_image, bands)
    write_csv(summary, folder / "summary.csv", LABEL)
    write_csv(per_image, folder / "per_image.csv", LABEL)
    write_csv(bands, folder / "bands.csv", LABEL)
    pilot_figure(bands, folder)
    figure(bands, folder)
    state = code_state()
    TEST_LOG.parent.mkdir(parents=True, exist_ok=True)
    with TEST_LOG.open("a", encoding="utf-8") as f:
        f.write(f"{datetime.now().isoformat(timespec='seconds')}\texp3_real_kalibrasyon\t{state}\t"
                f"ön deneme {len(pilot)} + değerlendirme {len(eval_images)} görüntü, {len(EVAL_METHODS)} yöntem "
                "(Southern eklendi), 2 seviye (yalnız ölçüm, ayar yok)\n")
    write_params(folder, "Deney 3 (gerçek) — merdivenle kalibrasyon", {
        "kume": "quantitation_ladder_gels (TEST kümesi; ayar yapılmadı)",
        "on_deneme": {"goruntuler": list(PILOT_IMAGES), "yontemler": list(PILOT_METHODS.values()), "seviye": LEVEL_DETECT,
                      "secim_kurali": "her üreticinin en küçük numaralı görüntüsü (sonuçlara bakmadan sabitlendi)"},
        "degerlendirme": {"goruntuler": [p.name for p in eval_images], "yontemler": list(EVAL_METHODS.values()),
                          "seviyeler": [LEVEL_MASK, LEVEL_DETECT],
                          "kural": "ön denemede kullanılmamış görüntülerin tamamı; kurallar koşudan önce sabitlendi"},
        "merdiven_secimi": "dosya adındaki NEB/Thermo (GelGenie makalesine göre bu iki merdiven kullanıldı)",
        "serit_kurali": "bant sayısı merdivenle eşleşen en soldaki şerit = kalibrasyon, sonraki = bilinmeyen",
        "eslesme": "üstten alta otomatik eşleme yalnız bant sayıları eşitse; yoksa 'eşleme yapılamadı'",
        "ayarlar": "config/image.yaml varsayılanları", "kod_durumu": state, "kaynak": SOURCE}, LABEL,
        notes=["Merdivene karşı merdiven ölçümü: bilinmeyen örnek de bir merdivendir (en iyi durum); "
               "sindirim örneklerindeki başarıyı göstermez.",
               "Seviye a: bant konumları GelGenie maskesinden (elle çizilmiş maske; şerit/bant merkezleri "
               "scripts/import_gelgenie.py ile otomatik türetildi, yaklaşık).",
               "Yerel interpolasyon merdiven noktalarından geçer: R² tanımsız; LOO yalnız iç bantlarda.",
               "Yerel ters ilişki (Southern) yöntemi literatüre (Elder ve Southern 1983) dayanarak seçildi; "
               "görüntüler daha önce diğer yöntemlerin değerlendirmesinde kullanıldı; varsayılan yöntem "
               "değiştirilmedi.",
               SOUTHERN_NOTE,
               "Elder ve Southern (1983) bulgusu bu küçük, yalnız merdivenden oluşan veri kümesinde tekrarlanmadı. "
               "Olası nedenler (hipotez, test edilmedi): piksel tabanlı konum ölçümünün gürültüsüne 4 noktalı uyumun "
               "duyarlılığı; kullanılan merdivenlerin sık bant yapısında yerel yarı logaritmik interpolasyonun "
               "yeterli olması.",
               "Southern uyumu kararsız olan bantlar 'tahmin yok (Southern uyumu başarısız)' olarak sayılır "
               "(uyum_basarisiz), puanlanmaz.",
               "Test kümesinden 2 görüntü (1_Thermo, 25_NEB) daha önce Modül 04 tanı adımında görsel incelendi "
               "(docs/RUN_REPORT_2026-12-07c.md); kalibrasyon için ayar yapılmadı."])
    print(summary.to_string())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
