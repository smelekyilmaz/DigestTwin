"""Deney 3 (literatür jeli) — aşama 1: beklenen bantlar (01) ve kuyu tespiti (04), TEST verisi.

Gel: DiBartolomeis 2011, CBE—Life Sci Educ 10(1):95–110, Figure 3 (CC BY-NC-SA 3.0),
data/gels/literature/dibartolomeis2011_fig3.jpg (the original file is never modified).

Stage 1 (this script):
* expected bands for lambda (NC_001416.1, linear) with Module 01: HindIII and
  HindIII + EcoRI; written into the gel's YAML under ``beklenen_bantlar``;
* Module 04 lane detection with the CURRENT settings (config/image.yaml), nothing
  tuned on this image. The only change allowed is a crop to the gel area
  (rulers and lettering removed); its box is written into the YAML;
* a numbered lane overlay: results/exp3_literature/lanes_overlay.png.
Which wells are M2 / M3 is decided by Merve (``lane_assignment``); this script does not guess.

Stage 1b (``--manuel-kontrol``): Merve's well assignment (2026-12-08, from the band pattern; the
labels are shifted). M3 left / right = automatic lanes 5 / 9. M2 left / right were NOT found
automatically; Merve read approximate x ranges from the overlay. Each manual range is only
re-centred on the peak of the Module 04 lane profile (column projection, current settings) inside
the range, never on band positions; peaks at the range edge are ignored (they climb into a
neighbouring well). Output: results/exp3_literature/lanes_manual_check.png; the YAML gets
``kuyu_atamasi``. Stage 2 waits for Merve's approval of this picture.

    python -m experiments.exp3_literature
    python -m experiments.exp3_literature --manuel-kontrol
"""

from __future__ import annotations

import sys
from dataclasses import replace
from pathlib import Path

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import yaml  # noqa: E402

from digesttwin.digest import digest  # noqa: E402
from digesttwin.image.lanes import detect_lanes, lane_profile  # noqa: E402
from digesttwin.image.loader import load_image  # noqa: E402
from digesttwin.image.preprocess import preprocess  # noqa: E402
from digesttwin.image.settings import load_image_config  # noqa: E402
from digesttwin.sequence_io import load_fasta  # noqa: E402
from experiments.common import ROOT, out_dir, parser, save_fig, style, write_params  # noqa: E402

NAME = "exp3_literature"
LABEL = "literatür jeli (DiBartolomeis 2011 Fig. 3, CC BY-NC-SA 3.0; TEST verisi)"
GEL_DIR = ROOT / "data" / "gels" / "literature"
IMAGE = GEL_DIR / "dibartolomeis2011_fig3.jpg"
META = GEL_DIR / "dibartolomeis2011_fig3.yaml"
LAMBDA = ROOT / "data" / "sequences" / "lambda_NC_001416.1.fasta"
DIGESTS = {"M2": ("HindIII",), "M3": ("HindIII", "EcoRI")}
# Gel area without the rulers (left x < 30, right x >= 436) and the lettering above the wells (y < 25);
# read from the row/column mean intensity of the image, not from band positions. (x0, y0, x1, y1), px.
CROP = (30, 25, 436, 516)
# Merve, 2026-12-08: automatic lane numbers (1-based, stage 1 overlay) and manual x ranges (original px, inclusive).
AUTO_LANES = {"M3 sol (Orientation A)": 5, "M3 sağ (Orientation B)": 9}
MANUAL_RANGES = {"M2 sol (Orientation A)": (57, 69), "M2 sağ (Orientation B)": (255, 268)}
LANE_ERROR = ("şerit sınırı hatası: otomatik şerit 1 iki kuyuyu birden kapsıyor (sol kenardaki ince bantlar M2, "
              "sağdaki iki kalın bant komşu plazmit kuyusu R)")


def centre_on_profile(profile: np.ndarray, x0: int, x1: int, offset: int) -> tuple[int, int, str]:
    """Shift the inclusive range [x0, x1] (original px) so its centre sits on the highest interior local
    maximum of the lane profile inside the range; keep the width. Edge values are not peaks."""
    xs = list(range(x0 + 1, x1))  # interior points only
    peaks = [x for x in xs if profile[x - offset] >= profile[x - 1 - offset] and profile[x - offset] >= profile[x + 1 - offset]]
    if not peaks:
        return x0, x1, "aralıkta iç tepe yok; hizalama yapılmadı"
    peak = max(peaks, key=lambda x: profile[x - offset])
    shift = int(round(peak - (x0 + x1) / 2))
    if shift == 0:
        return x0, x1, f"profil tepesi x={peak} aralığın ortasında; değişiklik yok"
    return x0 + shift, x1 + shift, f"profil tepesi x={peak}; aralık {shift:+d} px kaydırıldı ({x0}–{x1} → {x0 + shift}–{x1 + shift})"


def manual_check(folder: Path) -> dict:
    img, processed, res = detect(CROP)
    profile = lane_profile(processed.image, load_image_config().lanes)
    lanes = list(res.lanes)
    auto = {name: [CROP[0] + lanes[n - 1].x0, CROP[0] + lanes[n - 1].x1 - 1] for name, n in AUTO_LANES.items()}
    manual = {}
    for name, (x0, x1) in MANUAL_RANGES.items():
        a, b, note = centre_on_profile(profile, x0, x1, CROP[0])
        manual[name] = {"merve_araligi_px": [x0, x1], "hizalanmis_aralik_px": [a, b], "hizalama": note}
    rgb = np.stack([img.gray] * 3, axis=-1)
    fig, ax = plt.subplots(figsize=(rgb.shape[1] / 80, rgb.shape[0] / 80))
    ax.imshow(rgb)
    top, h = CROP[1], CROP[3] - CROP[1]
    for i, lane in enumerate(lanes, start=1):  # all automatic lanes, thin grey, for context
        ax.add_patch(plt.Rectangle((CROP[0] + lane.x0, top), lane.width, h, fill=False, ec="#9e9e9e", lw=0.5, ls=":"))
    for name, (x0, x1) in auto.items():
        ax.add_patch(plt.Rectangle((x0, top), x1 - x0 + 1, h, fill=False, ec="#ff9800", lw=1.2))
        ax.text((x0 + x1) / 2, top + 14, f"M3\n(ş{AUTO_LANES[name]})", color="#ff9800", ha="center", va="center",
                fontsize=6, fontweight="bold", bbox={"fc": "black", "ec": "none", "alpha": 0.7, "pad": 1})
    for name, info in manual.items():
        (m0, m1), (a, b) = info["merve_araligi_px"], info["hizalanmis_aralik_px"]
        ax.add_patch(plt.Rectangle((m0, top), m1 - m0 + 1, h, fill=False, ec="#e91e63", lw=0.8, ls="--"))
        ax.add_patch(plt.Rectangle((a, top), b - a + 1, h, fill=False, ec="#00e5ff", lw=1.2))
        ax.text((a + b) / 2, top + 14, "M2\n(elle)", color="#00e5ff", ha="center", va="center", fontsize=6,
                fontweight="bold", bbox={"fc": "black", "ec": "none", "alpha": 0.7, "pad": 1})
    ax.set_title("Kuyu ataması kontrolü — turuncu: M3 otomatik şerit; pembe kesikli: Merve'nin M2 aralığı; "
                 "camgöbeği: profil tepesine hizalanmış M2; gri: diğer otomatik şeritler", fontsize=6)
    ax.axis("off")
    ax.grid(False)
    save_fig(fig, folder / "lanes_manual_check.png", LABEL)
    return {"onay": "Merve, 2026-12-08 (bant desenine göre; etiketler kuyulara göre kayık)",
            "otomatik": {name: {"serit_no": AUTO_LANES[name], "x_px": auto[name]} for name in AUTO_LANES},
            "elle_yari_manuel": manual,
            "otomatik_bulunamayan": {"M2 sol (Orientation A)": LANE_ERROR,
                                     "M2 sağ (Orientation B)": "şerit 5 ile 6 arasındaki kuyu (üstünde 'M1' etiketi) "
                                                               "otomatik bulunamadı"},
            "durum": "manuel kontrol görseli Merve onayı bekliyor"}


def expected_bands() -> dict[str, dict]:
    """Module 01 digests of lambda (linear) for the M2 and M3 markers."""
    record = load_fasta(LAMBDA)
    out = {}
    for marker, enzymes in DIGESTS.items():
        d = digest(record.sequence, list(enzymes), False)
        out[marker] = {"enzimler": list(enzymes), "topoloji": "doğrusal",
                       "parcalar_bp": sorted(d.fragment_lengths, reverse=True),
                       "kaynak": f"digesttwin 01 + NC_001416.1 ({len(record.sequence)} bp)"}
    return out


def detect(crop: tuple[int, int, int, int] | None):
    cfg = load_image_config()
    img = load_image(IMAGE.read_bytes(), IMAGE.name, cfg.limits)
    processed = preprocess(img.gray, replace(cfg.preprocess, crop=crop))
    return img, processed, detect_lanes(processed.image, cfg.lanes)


def overlay(img, lanes, crop: tuple[int, int, int, int], folder: Path) -> None:
    rgb = np.asarray(img.rgb) if getattr(img, "rgb", None) is not None else np.stack([img.gray] * 3, axis=-1)
    x0c, y0c, x1c, y1c = crop
    h, w = rgb.shape[:2]
    fig, ax = plt.subplots(figsize=(w / 80, h / 80))
    ax.imshow(rgb, cmap="gray" if rgb.ndim == 2 else None)
    ax.add_patch(plt.Rectangle((x0c, y0c), x1c - x0c, y1c - y0c, fill=False, ec="#00bcd4", lw=0.8, ls="--"))
    for i, lane in enumerate(lanes, start=1):
        ax.add_patch(plt.Rectangle((x0c + lane.x0, y0c), lane.width, y1c - y0c, fill=False, ec="#ff9800", lw=0.8))
        ax.text(x0c + lane.center, y0c + 14, str(i), color="#ffeb3b", ha="center", va="center", fontsize=7,
                fontweight="bold", bbox={"fc": "black", "ec": "none", "alpha": 0.6, "pad": 1})
    ax.set_title(f"Kuyu tespiti (04, mevcut ayarlar; kırpma {crop}): {len(lanes)} şerit", fontsize=8)
    ax.axis("off")
    ax.grid(False)
    save_fig(fig, folder / "lanes_overlay.png", LABEL)


def main(argv: list[str] | None = None) -> int:
    p = parser(__doc__.splitlines()[0])
    p.add_argument("--manuel-kontrol", action="store_true", help="aşama 1b: Merve'nin kuyu ataması kontrol görseli")
    args = p.parse_args(argv)
    folder = out_dir(args, NAME)
    style()
    meta = yaml.safe_load(META.read_text(encoding="utf-8"))
    if args.manuel_kontrol:
        meta["kuyu_atamasi"] = manual_check(folder)
        meta["lane_assignment"] = "Merve onayladı (2026-12-08); M2 elle (yarı-manuel), görsel onayı bekleniyor"
        META.write_text(yaml.safe_dump(meta, allow_unicode=True, sort_keys=False, width=110), encoding="utf-8")
        print(yaml.safe_dump(meta["kuyu_atamasi"], allow_unicode=True, sort_keys=False, width=110))
        return 0
    meta["beklenen_bantlar"] = expected_bands()
    _, _, full = detect(None)
    img, _, cropped = detect(CROP)
    lanes = list(cropped.lanes)
    meta["kirpma"] = {"kutu_xyxy_px": list(CROP), "neden": "cetvel ve yazı jel alanı dışında bırakıldı (izin verilen tek değişiklik)",
                      "kirpmasiz_sonuc": f"{len(full.lanes)} şerit; {'; '.join(full.warnings)}"}
    meta["kuyu_tespiti"] = {"ayarlar": "config/image.yaml (değiştirilmedi)", "serit_sayisi": len(lanes),
                            "beklenen_kuyu_sayisi": "26 (her yarıda 13, figür etiketlerine göre)",
                            "seritler_x_px": [[CROP[0] + lane.x0, CROP[0] + lane.x1] for lane in lanes],
                            "uyarilar": list(cropped.warnings)}
    META.write_text(yaml.safe_dump(meta, allow_unicode=True, sort_keys=False, width=110), encoding="utf-8")
    overlay(img, lanes, CROP, folder)
    write_params(folder, "Deney 3 (literatür jeli) — aşama 1", {
        "goruntu": IMAGE.name, "kirpma_xyxy": list(CROP), "ayarlar": "config/image.yaml varsayılanları",
        "serit_sayisi": len(lanes), "kirpmasiz_serit_sayisi": len(full.lanes)}, LABEL, status="aşama 1 (kuyu ataması bekleniyor)",
        notes=["TEST verisi: bu görsele bakarak hiçbir algoritma parametresi değiştirilmedi.",
               "M1 (Promega PCR standardı) bant boyutları kaynakta yok; kullanılmaz.",
               "M2/M3 kuyu numaraları Merve tarafından onaylanacak; tahmin edilmedi."])
    print(f"kırpmasız: {len(full.lanes)} şerit {full.warnings}")
    print(f"kırpmalı: {len(lanes)} şerit: {meta['kuyu_tespiti']['seritler_x_px']}")
    for marker, info in meta["beklenen_bantlar"].items():
        print(marker, info["enzimler"], info["parcalar_bp"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
