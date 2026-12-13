"""Convert GelGenie segmentation masks into DigestTwin gel label files (YAML).

Data: GelGenie dataset (Aquilina et al., 2025), Zenodo DOI 10.5281/zenodo.14641949, CC BY 4.0.
Put the unpacked folders under data/gels/gelgenie/ (quantitation_ladder_gels/, nathan_gels/, ...).
__MACOSX/, "._*" and .DS_Store files are Mac leftovers and are ignored.

Pairing: <dataset>/{images,val_images,test_images}/<stem>.* <-> <dataset>/{masks,val_masks,test_masks}/<stem>.*
(same stem; the extension may differ, e.g. .jpg image and .tif mask).

Mask -> label (automatic; the GelGenie masks themselves are hand-drawn):
* foreground = every pixel that is not white (GelGenie: 0 = white background, 1 = brown band; read via the palette);
* band = one 8-connected foreground component (components smaller than --min-area px are dropped and counted);
  band centre y = component centroid (original image pixels);
* lane = a band joins the lane whose median x range it overlaps by >= 50 % of the narrower width, otherwise it
  starts a new lane; lane x range = union of its bands' x ranges.
  GelGenie has no lane annotation, so lanes are DERIVED from the bands (noted in each label file).
* bp is empty: the ladder product of the images is not known.

    python scripts/import_gelgenie.py                    # all pairs -> data/gels/gelgenie/labels/
    python scripts/import_gelgenie.py --evaluate 5       # + Module 04 detection (no ladder) on 5 test images
"""

from __future__ import annotations

import argparse
import sys
from dataclasses import dataclass
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import cv2  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from digesttwin.image.labels import LABEL_REAL, GelLabel, LabelBand, LabelLane, dump_label, parse_label  # noqa: E402

GELGENIE_DIR = ROOT / "data" / "gels" / "gelgenie"
SOURCE = "GelGenie (Aquilina vd., 2025), CC BY 4.0, Zenodo DOI 10.5281/zenodo.14641949"
LABELED_BY = "GelGenie ekibi (elle segmentasyon)"
SPLITS = {"train": ("images", "masks"), "val": ("val_images", "val_masks"), "test": ("test_images", "test_masks")}
IMAGE_EXT = {".jpg", ".jpeg", ".png", ".tif", ".tiff"}
MIN_AREA = 10
LANE_OVERLAP = 0.5  # a band joins a lane if it overlaps the lane's median x range by >= 50 % of the narrower width


@dataclass(frozen=True)
class Pair:
    dataset: str
    split: str
    image: Path
    mask: Path


def _files(folder: Path) -> dict[str, Path]:
    if not folder.is_dir():
        return {}
    return {p.stem: p for p in sorted(folder.iterdir())
            if p.is_file() and p.suffix.lower() in IMAGE_EXT and not p.name.startswith(("._", "."))}


def find_pairs(root: Path = GELGENIE_DIR) -> tuple[list[Pair], list[str]]:
    """Image/mask pairs and a list of problems (unpaired files)."""
    pairs, problems = [], []
    for ds in sorted(p for p in root.iterdir() if p.is_dir() and p.name not in ("__MACOSX", "labels")):
        for split, (img_dir, mask_dir) in SPLITS.items():
            images, masks = _files(ds / img_dir), _files(ds / mask_dir)
            for stem in sorted(set(images) | set(masks)):
                if stem in images and stem in masks:
                    pairs.append(Pair(ds.name, split, images[stem], masks[stem]))
                else:
                    problems.append(f"{ds.name}/{split}/{stem}: {'maske' if stem in images else 'görüntü'} yok")
    return pairs, problems


def read_mask(path: Path) -> np.ndarray:
    """Boolean foreground mask (True = band)."""
    raw = cv2.imread(str(path), cv2.IMREAD_COLOR)  # palette images are expanded to their colours
    if raw is None:
        raise ValueError(f"Maske okunamadı: {path}")
    return raw.min(axis=2) < 128  # white background (255,255,255) vs brown band


def mask_to_lanes(mask: np.ndarray, min_area: int = MIN_AREA) -> tuple[list[LabelLane], int]:
    """Lanes with band centres derived from the mask; returns (lanes, dropped small components)."""
    n, _, stats, centroids = cv2.connectedComponentsWithStats(mask.astype(np.uint8), connectivity=8)
    comps, dropped = [], 0
    for i in range(1, n):
        x, _, w, _, area = stats[i]
        if area < min_area:
            dropped += 1
            continue
        comps.append((float(x), float(x + w - 1), float(centroids[i][1])))
    comps.sort()
    groups: list[list[tuple[float, float, float]]] = []
    for c in comps:  # join the lane whose typical x range overlaps this band the most
        best, best_ov = None, 0.0
        for g in groups:
            r0, r1 = float(np.median([b[0] for b in g])), float(np.median([b[1] for b in g]))
            ov = (min(c[1], r1) - max(c[0], r0) + 1) / min(c[1] - c[0] + 1, r1 - r0 + 1)
            if ov > best_ov:
                best, best_ov = g, ov
        if best is not None and best_ov >= LANE_OVERLAP:
            best.append(c)
        else:
            groups.append([c])
    groups.sort(key=lambda g: float(np.median([b[0] for b in g])))
    lanes = []
    for k, g in enumerate(groups, start=1):
        bands = tuple(LabelBand(round(y, 2)) for y in sorted(c[2] for c in g))
        lanes.append(LabelLane(f"Şerit {k}", min(c[0] for c in g), max(c[1] for c in g), bands))
    return lanes, dropped


def make_label(pair: Pair, min_area: int = MIN_AREA, root: Path = GELGENIE_DIR) -> tuple[GelLabel, int]:
    """Label of one pair; ``root``: the GelGenie folder the paths in the notes are relative to."""
    lanes, dropped = mask_to_lanes(read_mask(pair.mask), min_area)
    notes = (
        f"GelGenie {pair.dataset}/{pair.split}; görüntü {pair.image.relative_to(root).as_posix()}, "
        f"maske {pair.mask.relative_to(root).as_posix()}.",
        "Bant maskesi GelGenie ekibince elle çizildi; şeritler ve bant merkezleri maskeden OTOMATİK çıkarıldı "
        "(scripts/import_gelgenie.py): bant = bağlı bileşen, merkez = ağırlık merkezi, şerit = x aralığı en az %50 örtüşen bantlar.",
        f"{min_area} px'ten küçük {dropped} bileşen atıldı.",
        "bp boş: merdiven ürünü bilinmiyor.",
    )
    label = GelLabel(image=pair.image.name, source=SOURCE, label=LABEL_REAL, lanes=tuple(lanes), labeled_by=LABELED_BY,
                     expert_checked=False, notes=notes)
    return label, dropped


def label_path(pair: Pair, out: Path) -> Path:
    return out / pair.dataset / pair.split / f"{pair.image.stem}.yaml"


def convert(pairs: list[Pair], out: Path, min_area: int) -> pd.DataFrame:
    rows = []
    for pair in pairs:
        label, dropped = make_label(pair, min_area)
        text = dump_label(label)
        parse_label(text)  # the written file must be readable by Module 04
        path = label_path(pair, out)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text, encoding="utf-8")
        rows.append({"veri_seti": pair.dataset, "bolum": pair.split, "goruntu": pair.image.name, "serit": len(label.lanes),
                     "bant": sum(len(lane.bands) for lane in label.lanes), "atilan_kucuk_bilesen": dropped,
                     "etiket_dosyasi": path.relative_to(ROOT).as_posix()})
    return pd.DataFrame(rows)


def evaluate_images(pairs: list[Pair], out: Path, n: int, folder: Path) -> pd.DataFrame:
    """Module 04 detection WITHOUT ladder on n test images (sorted; alternating datasets)."""
    from digesttwin.image.settings import load_image_config
    from experiments.gel_common import measure

    cfg = load_image_config()
    by_ds: dict[str, list[Pair]] = {}
    for p in pairs:
        if p.split == "test":
            by_ds.setdefault(p.dataset, []).append(p)
    chosen, lists = [], [sorted(v, key=lambda p: p.image.name) for _, v in sorted(by_ds.items())]
    while len(chosen) < n and any(lists):  # round robin over datasets
        for lst in lists:
            if lst and len(chosen) < n:
                chosen.append(lst.pop(0))
    rows = []
    for pair in chosen:
        label = parse_label(label_path(pair, out).read_text(encoding="utf-8"))
        try:
            m = measure(pair.image.read_bytes(), pair.image.name, label, None, cfg)
            ev = m.analysis.evaluation
            rows.append({"veri_etiketi": "gerçek (GelGenie)", "veri_seti": pair.dataset, "goruntu": pair.image.name,
                         "serit_etiket": m.lanes_expected, "serit_bulunan": m.lanes_found,
                         "serit_eslesen": len(ev.lane_pairs), "TP": m.tp, "FP": m.fp, "FN": m.fn,
                         "precision": ev.precision, "recall": ev.recall, "F1": ev.f1,
                         "ters_cevirme": m.analysis.processed.invert_reason, "hata": ""})
        except Exception as exc:  # report, never hide
            rows.append({"veri_etiketi": "gerçek (GelGenie)", "veri_seti": pair.dataset, "goruntu": pair.image.name,
                         "hata": f"{type(exc).__name__}: {exc}"})
    df = pd.DataFrame(rows)
    folder.mkdir(parents=True, exist_ok=True)
    df.to_csv(folder / "gelgenie_detection.csv", index=False, encoding="utf-8-sig")
    return df


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--root", type=Path, default=GELGENIE_DIR)
    ap.add_argument("--out", type=Path, default=GELGENIE_DIR / "labels")
    ap.add_argument("--min-area", type=int, default=MIN_AREA)
    ap.add_argument("--evaluate", type=int, default=0, help="Modül 04 tespitini bu kadar test görüntüsünde çalıştır")
    ap.add_argument("--eval-out", type=Path, default=ROOT / "results" / "tmp" / "gelgenie")
    args = ap.parse_args(argv)
    if not args.root.is_dir():
        print(f"GelGenie klasörü yok: {args.root} (veri bekleniyor).")
        return 0
    pairs, problems = find_pairs(args.root)
    for p in problems:
        print("UYARI:", p)
    summary = convert(pairs, args.out, args.min_area)
    print(f"{len(summary)} etiket dosyası yazıldı -> {args.out}")
    if not summary.empty:
        print(summary.groupby(["veri_seti", "bolum"])[["serit", "bant", "atilan_kucuk_bilesen"]].sum().to_string())
    if args.evaluate:
        df = evaluate_images(pairs, args.out, args.evaluate, args.eval_out)
        with pd.option_context("display.width", 250, "display.max_columns", 30):
            print(df.round(3).to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
