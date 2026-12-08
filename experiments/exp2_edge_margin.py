"""Deney 2 ek — band edge rule: choose ``edge_margin_px`` (k) on the DEVELOPMENT set only.

Rule (fixed before the run, 2026-12-08): a peak closer than k px to the top/bottom edge of the gel
region is not a band (digesttwin/image/bands.py). Evidence: nathan_gels/train UVP01941May142019.jpg,
manual lane x 820–880 -> "band" at y = 1018.54 (image height 1024): the gel edge.

* ``--set dev``: k in K_GRID on nathan_gels (37 images), every other setting from config/image.yaml.
  Choice: the k with the highest lane-independent band F1 (``bant_F1``); ties -> the smallest k.
  Lane-based F1 is reported too.
* ``--set test --k K``: the TEST set (quantitation_ladder_gels) once, k = 0 (before) and k = K
  (after) in the same run; the run is appended to results/exp2_gelgenie/test_kumesi_kosulari.log.
  Nothing is chosen on the test set.

    python -m experiments.exp2_edge_margin --set dev
    python -m experiments.exp2_edge_margin --set test --k 6
"""

from __future__ import annotations

import sys
from dataclasses import replace
from datetime import datetime
from pathlib import Path

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import pandas as pd  # noqa: E402

from digesttwin.image.labels import parse_label  # noqa: E402
from digesttwin.image.settings import load_image_config  # noqa: E402
from experiments.common import out_dir, parser, write_csv, write_params  # noqa: E402
from experiments.exp2_gelgenie import DATA_LABEL, LABEL_NOTE, LABELS_DIR, SETS, code_state, totals  # noqa: E402
from experiments.gel_common import measure  # noqa: E402
from scripts.import_gelgenie import GELGENIE_DIR, SOURCE, find_pairs, label_path  # noqa: E402

NAME = "exp2_gelgenie"
SUB = "kenar_marji"
K_GRID = (0, 2, 4, 6, 8, 10, 12, 15, 20, 25, 30)
RULE = "geliştirme kümesinde şeritten bağımsız bant F1 en yüksek olan k; eşitlikte en küçük k"


def evaluate_k(set_name: str, ks: tuple[int, ...]) -> pd.DataFrame:
    dataset = SETS[set_name]
    pairs = [p for p in find_pairs(GELGENIE_DIR)[0] if p.dataset == dataset]
    base = load_image_config()
    rows = []
    for k in ks:
        cfg = replace(base, bands=replace(base.bands, edge_margin_px=k))
        per = []
        for pair in pairs:
            label = parse_label(label_path(pair, LABELS_DIR).read_text(encoding="utf-8"))
            try:
                ev = measure(pair.image.read_bytes(), pair.image.name, label, None, cfg).analysis.evaluation
                per.append({"serit_TP": ev.tp, "serit_FP": ev.fp, "serit_FN": ev.fn,
                            "bant_TP": ev.band_free.tp, "bant_FP": ev.band_free.fp, "bant_FN": ev.band_free.fn, "hata": ""})
            except Exception as exc:  # reported, never hidden
                n = sum(len(lane.bands) for lane in label.lanes)
                per.append({"serit_TP": 0, "serit_FP": 0, "serit_FN": n, "bant_TP": 0, "bant_FP": 0, "bant_FN": n,
                            "hata": f"{type(exc).__name__}: {exc}"})
        df = pd.DataFrame(per)
        rows.append({"kume": set_name, "veri_seti": dataset, "k_px": k, "n_goruntu": len(df),
                     "hata_sayisi": int((df["hata"] != "").sum()), **totals(df, "bant"), **totals(df, "serit")})
        print(f"{set_name} k={k}: bant F1 {rows[-1]['bant_F1']:.4f}, şerit F1 {rows[-1]['serit_F1']:.4f}", flush=True)
    return pd.DataFrame(rows)


def main(argv: list[str] | None = None) -> int:
    ap = parser(__doc__.splitlines()[0])
    ap.add_argument("--set", choices=["dev", "test"], required=True)
    ap.add_argument("--k", type=int, help="test kümesi için geliştirme kümesinde seçilen k")
    args = ap.parse_args(argv)
    folder = out_dir(args, NAME) / SUB
    folder.mkdir(parents=True, exist_ok=True)
    state = code_state()
    if args.set == "dev":
        df = evaluate_k("dev", K_GRID)
        best = df.sort_values(["bant_F1", "k_px"], ascending=[False, True]).iloc[0]
        write_csv(df, folder / "dev_k_tarama.csv", DATA_LABEL)
        write_params(folder, "Deney 2 ek — kenar kuralı k seçimi (geliştirme kümesi)", {
            "kume": "dev (nathan_gels)", "k_izgarasi": list(K_GRID), "secim_kurali": RULE, "secilen_k": int(best["k_px"]),
            "kod": state, "kaynak": SOURCE}, DATA_LABEL, notes=[LABEL_NOTE, "Test kümesi bu seçimde kullanılmadı."])
        print(df.round(4).to_string(index=False))
        print(f"seçilen k = {int(best['k_px'])} ({RULE})")
        return 0
    if args.k is None:
        ap.error("--set test için --k gerekli (geliştirme kümesinde seçilen değer)")
    df = evaluate_k("test", (0, args.k))
    df.insert(2, "durum", ["önce (k=0)", f"sonra (k={args.k})"])
    write_csv(df, folder / "test_once_sonra.csv", DATA_LABEL)
    with (out_dir(args, NAME) / "test_kumesi_kosulari.log").open("a", encoding="utf-8") as log:
        log.write(f"{datetime.now().isoformat(timespec='seconds')}\tkenar_marji_once_sonra\t{state}\t"
                  f"k=0 ve k={args.k} (k geliştirme kümesinde seçildi; yalnız ölçüm, ayar yok)\n")
    print(df.round(4).to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
