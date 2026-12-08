"""Deney 2 (gerçek veri) — Module 04 lane/band detection on GelGenie gels, WITHOUT ladder.

Data: GelGenie (Aquilina et al., 2025), Zenodo DOI 10.5281/zenodo.14641949, CC BY 4.0
(data/gels/gelgenie/; labels from scripts/import_gelgenie.py).

Scientific protocol (fixed before any tuning):
* development (tuning) set: nathan_gels (37 images)        -> --set dev
* report (test) set:        quantitation_ladder_gels (35)   -> --set test
* "once" = current code before improvements, on BOTH sets; improvements are tuned on dev only;
  test is run once more at the end ("sonra"). Every test run is appended to test_kumesi_kosulari.log.
* Two metrics, both reported: lane-based (label lane paired with a detected lane first) and
  lane-independent band metric (digesttwin/image/evaluate.py). Tolerance: config/image.yaml.

    python -m experiments.exp2_gelgenie --set dev --tag once
    python -m experiments.exp2_gelgenie --table          # before/after table from the runs present
"""

from __future__ import annotations

import subprocess
import sys
from datetime import datetime
from pathlib import Path

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from digesttwin.image.labels import parse_label  # noqa: E402
from digesttwin.image.settings import load_image_config  # noqa: E402
from experiments.common import ROOT, out_dir, parser, waiting, write_csv, write_params  # noqa: E402
from experiments.gel_common import measure  # noqa: E402
from scripts.import_gelgenie import GELGENIE_DIR, SOURCE, convert, find_pairs, label_path  # noqa: E402

NAME = "exp2_gelgenie"
SETS = {"dev": "nathan_gels", "test": "quantitation_ladder_gels"}
DATA_LABEL = "gerçek (GelGenie)"
LABEL_NOTE = "Şerit etiketleri maskeden türetildi (yaklaşık); birbirine değen bantlar tek lekede birleşmiş olabilir."
LABELS_DIR = GELGENIE_DIR / "labels"


TEST_K0_NOTE = (
    "**Not:** Test kümesi k = 0 için iki kayıt vardır. Bu tabloda iyileştirme sonrası koşusu kullanılır (ec592f6: "
    "bant FP 689, F1 0,7654). Kenar kuralı karşılaştırmasında ise aynı kod sürümüyle yapılan tek seferlik önce/sonra "
    "koşusu kullanılır (ebc2779; results/exp2_gelgenie/kenar_marji/test_once_sonra.csv: k = 0 FP 668, F1 0,7670 → "
    "k = 30 FP 606, F1 0,7710). Nihai (k = 30) satırları commit'lenmiş kodla (8cd9b90) yeniden koşuldu; sonuçlar "
    "birebir aynı (tekrarlanabilirlik kontrolü, 2026-12-08).")


def code_state() -> str:
    def git(*args: str) -> subprocess.CompletedProcess:
        return subprocess.run(["git", *args], cwd=ROOT, capture_output=True, text=True, timeout=10)
    try:
        commit = git("rev-parse", "--short", "HEAD").stdout.strip()
        dirty = bool(git("status", "--porcelain", "--", "digesttwin", "config", "experiments", "scripts").stdout.strip())
        return commit + (" + kaydedilmemiş değişiklik" if dirty else "")
    except (OSError, subprocess.SubprocessError):
        return "bilinmiyor"


def _ratio(a: int, b: int) -> float | None:
    return a / b if b else None


def totals(df: pd.DataFrame, prefix: str) -> dict:
    tp, fp, fn = (int(df[f"{prefix}_{k}"].sum()) for k in ("TP", "FP", "FN"))
    p, r = _ratio(tp, tp + fp), _ratio(tp, tp + fn)
    f1 = 2 * p * r / (p + r) if p and r else 0.0
    return {f"{prefix}_TP": tp, f"{prefix}_FP": fp, f"{prefix}_FN": fn, f"{prefix}_P": p, f"{prefix}_R": r, f"{prefix}_F1": f1}


def run(set_name: str, tag: str, folder: Path) -> pd.DataFrame | None:
    dataset = SETS[set_name]
    folder.mkdir(parents=True, exist_ok=True)
    pairs = [p for p in find_pairs(GELGENIE_DIR)[0] if p.dataset == dataset] if GELGENIE_DIR.is_dir() else []
    if not pairs:
        waiting(folder, "Deney 2 — GelGenie", f"{dataset} bulunamadı (data/gels/gelgenie/). README 'GelGenie' bölümü.")
        return None
    convert([p for p in pairs if not label_path(p, LABELS_DIR).exists()], LABELS_DIR, 10)
    cfg = load_image_config()
    rows = []
    for pair in pairs:
        label = parse_label(label_path(pair, LABELS_DIR).read_text(encoding="utf-8"))
        row = {"veri_etiketi": DATA_LABEL, "kume": set_name, "veri_seti": dataset, "bolum": pair.split,
               "goruntu": pair.image.name, "serit_etiket": len(label.lanes)}
        try:
            m = measure(pair.image.read_bytes(), pair.image.name, label, None, cfg)
            ev = m.analysis.evaluation
            row.update({"serit_bulunan": m.lanes_found, "serit_eslesen": len(ev.lane_pairs),
                        "serit_TP": ev.tp, "serit_FP": ev.fp, "serit_FN": ev.fn,
                        "bant_TP": ev.band_free.tp, "bant_FP": ev.band_free.fp, "bant_FN": ev.band_free.fn,
                        "ters_cevirme": m.analysis.processed.invert_reason, "hata": ""})
        except Exception as exc:  # reported per image, never hidden
            n = sum(len(lane.bands) for lane in label.lanes)
            row.update({"serit_bulunan": 0, "serit_eslesen": 0, "serit_TP": 0, "serit_FP": 0, "serit_FN": n,
                        "bant_TP": 0, "bant_FP": 0, "bant_FN": n, "hata": f"{type(exc).__name__}: {exc}"})
        rows.append(row)
    df = pd.DataFrame(rows)
    summary = pd.DataFrame([{"veri_etiketi": DATA_LABEL, "kume": set_name, "veri_seti": dataset, "etiket": tag,
                             "kod": code_state(), "kenar_marji_px": cfg.bands.edge_margin_px, "n_goruntu": len(df), "hata_sayisi": int((df["hata"] != "").sum()),
                             **totals(df, "serit"), **totals(df, "bant")}])
    write_csv(df, folder / "per_image.csv", DATA_LABEL)
    write_csv(summary, folder / "summary.csv", DATA_LABEL)
    write_params(folder, f"Deney 2 — GelGenie ({set_name}: {dataset}, {tag})", {
        "kume": set_name, "veri_seti": dataset, "etiket": tag, "kod": code_state(), "merdiven": "yok (bp boş)",
        "tolerans_px": cfg.tolerance_px, "goruntu_ayarlari": "config/image.yaml", "kaynak": SOURCE,
        "olcutler": ["şerit tabanlı (önce şerit eşleşmesi)", "şeritten bağımsız bant ölçütü"]},
        DATA_LABEL, notes=[LABEL_NOTE, "Ayar yalnız geliştirme kümesinde (nathan_gels) yapılır; test kümesi "
                           "(quantitation_ladder_gels) ayar için kullanılmaz.", f"Kaynak: {SOURCE}."])
    if set_name == "test":
        with (folder.parent / "test_kumesi_kosulari.log").open("a", encoding="utf-8") as log:
            log.write(f"{datetime.now().isoformat(timespec='seconds')}\t{tag}\t{code_state()}\n")
    return summary


def table(root: Path) -> pd.DataFrame | None:
    frames = [pd.read_csv(p, encoding="utf-8-sig") for p in sorted(root.glob("*/summary.csv"))]
    if not frames:
        return None
    df = pd.concat(frames, ignore_index=True)
    if "kenar_marji_px" not in df.columns:
        df["kenar_marji_px"] = np.nan
    df["kenar_marji_px"] = df["kenar_marji_px"].fillna(0).astype(int)  # runs before the edge rule existed: k = 0
    df["kenar_kurali"] = np.where(df["kenar_marji_px"] == 0, "kenar kuralı öncesi (k=0)", "nihai (k=" + df["kenar_marji_px"].astype(str) + ")")
    cols = ["kume", "veri_seti", "etiket", "kod", "kenar_marji_px", "kenar_kurali", "n_goruntu", "serit_P", "serit_R", "serit_F1", "bant_P", "bant_R", "bant_F1",
            "serit_TP", "serit_FP", "serit_FN", "bant_TP", "bant_FP", "bant_FN"]
    df = df.sort_values(["kume", "etiket"], key=lambda s: s.map({"dev": 0, "test": 1, "once": 0, "sonra": 1, "kenar30": 2}).fillna(3))[cols]
    df.insert(0, "veri_etiketi", DATA_LABEL)
    df.to_csv(root / "once_sonra.csv", index=False, encoding="utf-8-sig")
    lines = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    for r in df[cols].itertuples(index=False):
        lines.append("| " + " | ".join(f"{v:.3f}" if isinstance(v, float) else str(v) for v in r) + " |")
    (root / "once_sonra.md").write_text(
        f"### Deney 2 — GelGenie, merdivensiz tespit: önce / sonra\n\nVeri: {DATA_LABEL}. {LABEL_NOTE}\n"
        f"Geliştirme kümesi: nathan_gels; test kümesi: quantitation_ladder_gels (ayar için kullanılmadı).\n\n"
        + "\n".join(lines) + f"\n\n{TEST_K0_NOTE}\n", encoding="utf-8")
    return df


def main(argv: list[str] | None = None) -> int:
    ap = parser(__doc__.splitlines()[0])
    ap.add_argument("--set", choices=list(SETS))
    ap.add_argument("--tag", default="once", help="once | sonra | ara1 ... (klasör adı)")
    ap.add_argument("--table", action="store_true", help="mevcut koşulardan önce/sonra tablosu")
    args = ap.parse_args(argv)
    root = out_dir(args, NAME)
    if args.table:
        df = table(root)
        print("Koşu yok." if df is None else df.round(3).to_string(index=False))
        return 0
    if not args.set:
        ap.error("--set dev|test veya --table gerekli")
    summary = run(args.set, args.tag, root / f"{args.set}_{args.tag}")
    if summary is not None:
        with pd.option_context("display.width", 250, "display.max_columns", 40):
            print(summary.round(3).to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
