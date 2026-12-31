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
Which wells are M2 / M3 is decided by the DigestTwin team (``lane_assignment``); this script does not guess.

Stage 1b (``--manuel-kontrol``): the team's well assignment (2026-12-08, from the band pattern; the
labels are shifted). M3 left / right = automatic lanes 5 / 9. M2 left / right were NOT found
automatically; the team read approximate x ranges from the overlay. Each manual range is only
re-centred on the peak of the Module 04 lane profile (column projection, current settings) inside
the range, never on band positions; peaks at the range edge are ignored (they climb into a
neighbouring well). Output: results/exp3_literature/lanes_manual_check.png; the YAML gets
``kuyu_atamasi``. Stage 2 waits for the team's approval of this picture.

Stage 2 (``--asama2``; ranges approved by the team 2026-12-08, frozen in the YAML): the official
AUTOMATIC result (M2 wells not found, no automatic end-to-end comparison) and, labelled
SEMI-MANUAL, Test A (M2 ladder -> M3 sample) and Test B (M3 ladder -> M2 sample) in both halves,
each with local interpolation (Module 04 default) and linear calibration. Rules fixed before the
run: ladder sizes = Module 01 fragments merged with the Module 05 co-migration rule (gel.yaml);
automatic top-down pairing only when band counts agree (no manual mapping); DNA source
bacterial/plasmid/phage (lambda); Module 04/05 settings unchanged.

    python -m experiments.exp3_literature
    python -m experiments.exp3_literature --manuel-kontrol
    python -m experiments.exp3_literature --asama2
    python -m experiments.exp3_literature --asama2 --posthoc-kenar

The official stage-2 run (commit ebc2779) used band edge rule k = 0 (the rule did not exist yet);
``--asama2`` keeps k = 0 so it reproduces the official result. ``--posthoc-kenar`` re-runs once
with the k chosen on the development set (config/image.yaml) into posthoc_kenar_marji/,
labelled "düzeltme sonrası, post-hoc, resmi değil".
"""

from __future__ import annotations

import json
import sys
from dataclasses import replace
from pathlib import Path

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import yaml  # noqa: E402

from digesttwin.compare.comparison import compare  # noqa: E402
from digesttwin.compare.expert import load_rules  # noqa: E402
from digesttwin.compare.fuzzy import load_fuzzy_config  # noqa: E402
from digesttwin.compare.matching import expected_bands as match_expected  # noqa: E402
from digesttwin.digest import digest  # noqa: E402
from digesttwin.enzymes import load_catalog  # noqa: E402
from digesttwin.gel.ladders import Ladder  # noqa: E402
from digesttwin.gel.virtual_gel import load_gel_settings  # noqa: E402
from digesttwin.image.analysis import analyse  # noqa: E402
from digesttwin.image.bands import detect_bands  # noqa: E402
from digesttwin.image.calibration import METHOD_LABELS, METHOD_LINEAR, METHOD_LOCAL  # noqa: E402
from digesttwin.image.lanes import LaneBox  # noqa: E402
from digesttwin.models import DNA_SOURCE_BACTERIAL  # noqa: E402
from digesttwin.image.lanes import detect_lanes, lane_profile  # noqa: E402
from digesttwin.image.loader import load_image  # noqa: E402
from digesttwin.image.preprocess import preprocess  # noqa: E402
from digesttwin.image.settings import load_image_config  # noqa: E402
from digesttwin.sequence_io import load_fasta  # noqa: E402
from experiments.common import ROOT, out_dir, parser, save_fig, style, write_csv, write_params  # noqa: E402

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
# DigestTwin ekibi, 2026-12-08: automatic lane numbers (1-based, stage 1 overlay) and manual x ranges (original px, inclusive).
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
    ax.set_title("Kuyu ataması kontrolü — turuncu: M3 otomatik şerit; pembe kesikli: ekibin M2 aralığı; "
                 "camgöbeği: profil tepesine hizalanmış M2; gri: diğer otomatik şeritler", fontsize=6)
    ax.axis("off")
    ax.grid(False)
    save_fig(fig, folder / "lanes_manual_check.png", LABEL)
    return {"onay": "DigestTwin ekibi, 2026-12-08 (bant desenine göre; etiketler kuyulara göre kayık)",
            "otomatik": {name: {"serit_no": AUTO_LANES[name], "x_px": auto[name]} for name in AUTO_LANES},
            "elle_yari_manuel": manual,
            "otomatik_bulunamayan": {"M2 sol (Orientation A)": LANE_ERROR,
                                     "M2 sağ (Orientation B)": "şerit 5 ile 6 arasındaki kuyu (üstünde 'M1' etiketi) "
                                                               "otomatik bulunamadı"},
            "durum": "manuel kontrol görseli ekip onayı bekliyor"}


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
    p.add_argument("--manuel-kontrol", action="store_true", help="aşama 1b: ekibin kuyu ataması kontrol görseli")
    p.add_argument("--asama2", action="store_true", help="aşama 2: resmi otomatik sonuç + yarı-manuel 4 karşılaştırma")
    p.add_argument("--posthoc-kenar", action="store_true",
                   help="aşama 2'yi bant kenar kuralıyla (config k) bir kez, posthoc_kenar_marji/ klasörüne çalıştır")
    args = p.parse_args(argv)
    folder = out_dir(args, NAME)
    posthoc_k = load_image_config().bands.edge_margin_px if args.posthoc_kenar else None
    if posthoc_k is not None:
        global LABEL
        LABEL = f"{LABEL}; {POSTHOC}"
        folder = folder / "posthoc_kenar_marji"
        folder.mkdir(parents=True, exist_ok=True)
    style()
    meta = yaml.safe_load(META.read_text(encoding="utf-8"))
    if args.asama2:
        if "onaylandı" not in str(meta.get("kuyu_atamasi", {}).get("durum", "")):
            print("Kuyu ataması onaylanmamış (YAML kuyu_atamasi.durum); aşama 2 çalıştırılmadı.")
            return 1
        rows = stage2(folder, meta, OFFICIAL_EDGE_MARGIN_PX if posthoc_k is None else posthoc_k)
        write_summary(folder, rows, posthoc_k)
        write_params(folder, "Deney 3 (literatür jeli) — aşama 2" + ("" if posthoc_k is None else f" ({POSTHOC})"), {
            "bant_kenar_marji_px": OFFICIAL_EDGE_MARGIN_PX if posthoc_k is None else posthoc_k,
            "resmi_otomatik_sonuc": AUTO_RESULT, "yari_manuel": SEMI, "testler": TESTS, "kalibrasyon": list(METHODS_2),
            "kirpma_xyxy": list(CROP), "ayarlar": "config/image.yaml, fuzzy.yaml, gel.yaml, expert_rules.yaml (değiştirilmedi)",
            "kuyu_atamasi": meta["kuyu_atamasi"]}, LABEL, status="aşama 2 tamamlandı",
            notes=["TEST verisi: bu görsele bakarak hiçbir algoritma parametresi değiştirilmedi.",
                   "Kuyular bant desenine bakılarak eşleştirildi (DigestTwin ekibi); figür açıklamasındaki M2 = λ/HindIII, "
                   "M3 = λ/HindIII+EcoRI bilgisiyle tutarlı.",
                   f"Sol M2'deki fazla bantlar: '{LEAK_NOTE}'."])
        print(pd.DataFrame(rows)[["test", "yari", "kalibrasyon", "merdiven_seridi_bant", "merdiven_bant_beklenen",
                                  "kalibrasyon_durumu", "eslesen", "eksik", "fazla", "ort_mutlak_hata_yuzde", "kapsama",
                                  "uyum_puani"]].to_string())
        return 0
    if args.manuel_kontrol:
        meta["kuyu_atamasi"] = manual_check(folder)
        meta["lane_assignment"] = "DigestTwin ekibi onayladı (2026-12-08); M2 elle (yarı-manuel), görsel onayı bekleniyor"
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
               "M2/M3 kuyu numaraları ekip tarafından onaylanacak; tahmin edilmedi."])
    print(f"kırpmasız: {len(full.lanes)} şerit {full.warnings}")
    print(f"kırpmalı: {len(lanes)} şerit: {meta['kuyu_tespiti']['seritler_x_px']}")
    for marker, info in meta["beklenen_bantlar"].items():
        print(marker, info["enzimler"], info["parcalar_bp"])
    return 0


# --- stage 2 ---------------------------------------------------------------------------------------------------

OFFICIAL_EDGE_MARGIN_PX = 0  # the official run predates the edge rule
POSTHOC = "düzeltme sonrası, post-hoc, resmi değil"
AUTO_RESULT = ("M2 kuyuları tespit edilemedi (2/2), M3 bulundu (2/2); otomatik uçtan uca karşılaştırma yapılamadı.")
SEMI = "YARI-MANUEL (M2 kuyusu elle koordinat, M3 otomatik şerit)"
LEAK_NOTE = "komşu kuyudan sızma olabilir (hipotez)"
METHODS_2 = (METHOD_LOCAL, METHOD_LINEAR)  # local = Module 04 default; linear for comparison
HALVES = {"sol": ("M2 sol (Orientation A)", "M3 sol (Orientation A)"),
          "sağ": ("M2 sağ (Orientation B)", "M3 sağ (Orientation B)")}
TESTS = {"A": ("M2", "M3"), "B": ("M3", "M2")}  # (ladder marker, sample marker)


def ladder_from(marker: str, info: dict, threshold: float) -> Ladder:
    """Ladder sizes = Module 01 fragments merged with the Module 05 co-migration rule (gel.yaml threshold)."""
    merged = [round(b.bp) for b in match_expected(info["parcalar_bp"], threshold)]
    return Ladder(f"{marker} λ/{'+'.join(info['enzimler'])} (digesttwin 01, NC_001416.1)", tuple(sorted(merged, reverse=True)),
                  info["kaynak"] + f"; birlikte göç eşiği {threshold} (gel.yaml) ile birleştirildi")


def lane_boxes(meta: dict, half: str) -> dict[str, LaneBox]:
    """Approved lanes in processed (cropped) px: M2 manual range, M3 automatic lane (frozen in the YAML)."""
    m2_key, m3_key = HALVES[half]
    a, b = meta["kuyu_atamasi"]["elle_yari_manuel"][m2_key]["hizalanmis_aralik_px"]
    c, d = meta["kuyu_atamasi"]["otomatik"][m3_key]["x_px"]
    off = CROP[0]
    return {"M2": LaneBox(a - off, b - off + 1, f"M2 {half} (elle)", manual=True),
            "M3": LaneBox(c - off, d - off + 1, f"M3 {half} (otomatik şerit {meta['kuyu_atamasi']['otomatik'][m3_key]['serit_no']})")}


def band_table(out, half: str, sample: str) -> pd.DataFrame:
    table = out.table()
    y_by_no = {o.number: o.y for o in out.observed}
    table.insert(0, "y_islenmis_px", [None if pd.isna(n) else round(y_by_no[int(n)], 2) for n in table["Gözlenen bant no"]])
    table.insert(1, "y_orijinal_px", [None if v is None else round(v + CROP[1], 2) for v in table["y_islenmis_px"]])
    if half == "sol" and sample == "M2":
        table.loc[table["Durum"] == "fazla", "Not"] = LEAK_NOTE
    return table


def overlay_2(processed, lanes, analysis, out, path: Path, title: str) -> None:
    fig, ax = plt.subplots(figsize=(4.2, 5.2))
    x0 = max(0, min(l.x0 for l in lanes) - 40)
    x1 = min(processed.image.shape[1], max(l.x1 for l in lanes) + 40)
    ax.imshow(processed.image[:, x0:x1], cmap="gray", extent=(x0, x1, processed.image.shape[0], 0))
    colours = {0: "#ffeb3b", 1: "#00e5ff"}
    for i, lane in enumerate(lanes):
        ax.add_patch(plt.Rectangle((lane.x0, 0), lane.width, processed.image.shape[0], fill=False, ec=colours[i], lw=0.8))
        ax.text(lane.center, 6, ("merdiven: " if i == 0 else "örnek: ") + lane.name, color=colours[i], fontsize=5,
                ha="center", va="top", bbox={"fc": "black", "ec": "none", "alpha": 0.7, "pad": 1})
    for band in analysis.bands:
        lane = lanes[band.lane]
        bp, _ = analysis.estimate(band)
        ax.plot([lane.x0 - 4, lane.x0 - 1], [band.y, band.y], color=colours[band.lane], lw=0.8)
        if band.lane == 1:
            ax.text(lane.x1 + 2, band.y, "—" if bp is None else f"{bp:,.0f}".replace(",", " "), color="white",
                    fontsize=5, va="center")
    ax.set_title(title, fontsize=6)
    ax.axis("off")
    ax.grid(False)
    save_fig(fig, path, LABEL + "; " + SEMI)


def stage2(folder: Path, meta: dict, edge_margin_px: int) -> list[dict]:
    base = load_image_config()
    cfg = replace(base, bands=replace(base.bands, edge_margin_px=edge_margin_px))
    gel_cfg, _ = load_gel_settings()
    threshold = gel_cfg.comigration_log10_threshold
    fuzzy_cfg, rules = load_fuzzy_config(), load_rules()
    seq = load_fasta(LAMBDA).sequence
    meth = {e.name: e.methylation_map for e in load_catalog().enzymes}
    img, processed, _ = detect(CROP)
    rows = []
    for test, (lad, smp) in TESTS.items():
        for half in HALVES:
            boxes = lane_boxes(meta, half)
            lanes = [replace(boxes[lad], is_ladder=True), boxes[smp]]
            bands = detect_bands(processed.image, lanes, cfg.bands, processed.gel_region)
            ladder = ladder_from(lad, meta["beklenen_bantlar"][lad], threshold)
            sample = meta["beklenen_bantlar"][smp]
            n_lad = sum(b.lane == 0 for b in bands)
            for method in METHODS_2:
                tag = f"test{test}_{'sol' if half == 'sol' else 'sag'}_{method}"
                analysis = analyse(image_name=IMAGE.name, image_sha=img.sha256, processed=processed, lanes=lanes,
                                   bands=bands, ladder=ladder, mapping=None, label=None, tolerance_px=cfg.tolerance_px,
                                   min_linear=cfg.min_points_linear, min_quadratic=cfg.min_points_quadratic, method=method)
                analysis = replace(analysis, data_label=SEMI)
                out = compare(fragments=sample["parcalar_bp"], enzymes=tuple(sample["enzimler"]),
                              source="Modül 01 (λ NC_001416.1, doğrusal)", analysis=analysis, lane_index=1,
                              fuzzy_cfg=fuzzy_cfg, rules=rules, comigration_threshold=threshold, sequence=seq,
                              circular=False, methylation=meth, dna_source=DNA_SOURCE_BACTERIAL)
                table = band_table(out, half, smp) if out.match is not None else pd.DataFrame()
                if len(table):
                    write_csv(table, folder / f"{tag}_bantlar.csv", LABEL + "; " + SEMI)
                (folder / f"{tag}_ozet.json").write_text(json.dumps(
                    {"etiket": SEMI, "test": test, "yari": half, "merdiven": lad, "ornek": smp, "kalibrasyon": method,
                     "kalibrasyon_notu": analysis.calibration_note, "merdiven_seridi_bant_sayisi": n_lad,
                     "merdiven_bant_sayisi": len(ladder.bands_bp), "05": out.summary()},
                    ensure_ascii=False, indent=2, default=str), encoding="utf-8")
                if method == METHOD_LOCAL:
                    overlay_2(processed, lanes, analysis, out, folder / f"test{test}_{'sol' if half == 'sol' else 'sag'}_overlay.png",
                              f"Test {test}, {half} yarı — merdiven {lad}, örnek {smp} ({METHOD_LABELS[method]})\n{SEMI}")
                ex = out.expert
                m = out.match
                rows.append({
                    "test": test, "yari": half, "merdiven": lad, "ornek": smp, "kalibrasyon": METHOD_LABELS[method],
                    "merdiven_seridi_bant": n_lad, "merdiven_bant_beklenen": len(ladder.bands_bp),
                    "merdiven_bant_y_px": ", ".join(f"{b.y:.1f}" for b in bands if b.lane == 0),
                    "merdiven_bp": ", ".join(str(v) for v in ladder.bands_bp),
                    "goruntu_yuksekligi_px": int(processed.image.shape[0]),
                    "kalibrasyon_durumu": "kuruldu" if analysis.calibration else f"kurulamadı: {analysis.calibration_note}",
                    "ornek_seridi_bant": sum(b.lane == 1 for b in bands), "beklenen_bant": len(out.expected),
                    "eslesen": None if m is None else len(m.pairs), "eksik": None if m is None else len(m.missing),
                    "fazla": None if m is None else len(m.extra),
                    "kalibrasyon_disi_beklenen": None if m is None else len(m.excluded_expected),
                    "ort_mutlak_hata_yuzde": None if m is None or m.mean_abs_error_pct is None else round(m.mean_abs_error_pct, 2),
                    "kapsama": None if out.coverage is None else round(out.coverage, 3),
                    "uyum_puani": None if out.fuzzy.score is None else round(out.fuzzy.score, 1), "kategori": out.fuzzy.category, "puan_yok_nedeni": out.fuzzy.reason,
                    "kapsama_uyarisi": out.coverage_warning,
                    "uzman_mesaji": None if ex is None else ex.message,
                    "uzman_aciklamalari": None if ex is None else " | ".join(f"[{f.rule.id}] {f.rule.name} ({f.level}): {f.evidence}" for f in ex.explanations),
                    "uzman_notlari": None if ex is None else " | ".join(f"[{f.rule.id}] {f.note or f.evidence}" for f in ex.notes + ex.info),
                })
    return rows


def write_summary(folder: Path, rows: list[dict], posthoc_k: int | None = None) -> None:
    df = pd.DataFrame(rows)
    tag = LABEL + "; " + SEMI + ("" if posthoc_k is None else f"; {POSTHOC}")
    write_csv(df, folder / "karsilastirmalar.csv", tag)
    lines = ["# Deney 3 (literatür jeli) — özet" + ("" if posthoc_k is None else f" — {POSTHOC.upper()}"), ""]
    if posthoc_k is not None:
        lines += [f"**{POSTHOC.capitalize()}.** Bant kenar kuralı k = {posthoc_k} px (geliştirme kümesinde seçildi; "
                  "experiments/exp2_edge_margin.py). Resmi sonuç ../ozet.md'dedir ve DEĞİŞMEDİ; bu koşu yalnız bilgi "
                  "içindir, bir kez çalıştırıldı.", ""]
    lines += [
             f"Veri: {LABEL}. DiBartolomeis SM, CBE—Life Sci Educ 2011;10(1):95–110, Figure 3 "
             "(DOI 10.1187/cbe.10-07-0098, PMC3046893), CC BY-NC-SA 3.0. TEST verisi: bu görsele göre hiçbir "
             "algoritma parametresi değiştirilmedi; dev set (nathan_gels) ile karıştırılmaz.", "",
             "## Resmi sonuç (otomatik)", "", f"**{AUTO_RESULT}**", "",
             "- M2 sol: şerit sınırı hatası (otomatik şerit 1 iki kuyuyu kapsıyor: M2 ve komşu plazmit kuyusu R).",
             "- M2 sağ: kuyu (şerit 5 ile 6 arası) otomatik bulunamadı.",
             "- Kuyu tespiti için yalnız jel alanına kırpıldı (x 30–436, y 25–516); kırpmasız 0 şerit, kırpmalı 9/26 şerit.", "",
             f"## {SEMI} — 4 karşılaştırma × 2 kalibrasyon", "",
             "Kuyu ataması DigestTwin ekibi (2026-12-08, bant desenine göre). M2 aralıkları elle (profil tepesine hizalı: sol 56–68, "
             "sağ 253–266 px), M3 otomatik şerit 5 / 9. Merdiven bp = 01 parçaları, 05 birlikte göç kuralıyla (gel.yaml "
             "0,02) birleştirilmiş; bant sayısı eşit değilse eşleme yapılmaz (elle eşleme yok). DNA kaynağı: "
             "bakteri / plazmit / faj (λ). Kalibrasyon: yerel interpolasyon (04 varsayılanı) ve doğrusal.", ""]
    cols = ["test", "yari", "kalibrasyon", "merdiven_seridi_bant", "merdiven_bant_beklenen", "kalibrasyon_durumu",
            "eslesen", "eksik", "fazla", "kalibrasyon_disi_beklenen", "ort_mutlak_hata_yuzde", "kapsama", "uyum_puani", "kategori"]
    lines.append("| " + " | ".join(cols) + " |")
    lines.append("|" + "---|" * len(cols))
    for r in rows:
        lines.append("| " + " | ".join("—" if r[c] is None or (isinstance(r[c], float) and pd.isna(r[c])) else str(r[c]) for c in cols) + " |")
    lines += ["", "### Merdiven şeridi bant konumları (işlenmiş görüntü, y px; yükseklik "
              f"{rows[0]['goruntu_yuksekligi_px']} px)", ""]
    seen = set()
    for r in rows:
        key = (r["test"], r["yari"])
        if key not in seen:
            seen.add(key)
            lines.append(f"- Test {r['test']}, {r['yari']} (merdiven {r['merdiven']}): {r['merdiven_seridi_bant']} bant, "
                         f"y = {r['merdiven_bant_y_px']}; merdiven bp = {r['merdiven_bp']}")
    if posthoc_k is None:
        lines += ["", "### İnceleme notu (sonuçlar görüldükten sonra yazıldı; sonuç değiştirilmedi)", "",
              "- Test A sol: merdiven şeridinde bant sayısı (7) merdivenle tesadüfen eşit. 7. tespit y = 482,2 px, yani "
              "işlenmiş görüntünün alt kenarında (yükseklik 491 px); üstten alta eşlemede 564 bp ile eşlendi. Sağ M2'de "
              "aynı ilk 6 bant var, bu tespit yok; 564 bp bandı iki yarıda da tespit edilmedi. Alt kenardaki tespitin "
              "kenar artefaktı olması hipotezdir (test edilmedi). Sonuç: 2 027 bp'nin altındaki tahminler bu yanlış "
              "olabilecek noktaya dayanır; Test A sol puanı (73,8 yerel / 15,2 doğrusal) bu nedenle güvenilir sayılmamalı. "
              "Sayı eşitliği doğru eşlemeyi garanti etmez (Deney 3 gerçek, 10_Thermo ile aynı durum).",
              "- Betimsel (sonradan): Test A sol, yerel interpolasyon, yalnız gerçek merdiven noktaları arasında kalan "
              "eşleşmeler (beklenen ≥ 2 027 bp): % hata +8,90 (21 226), +3,39 (5 060 = 5 148 + 4 973), +2,80 (4 268), "
              "+4,53 (3 530), −0,96 (2 027). Bu alt küme önceden belirlenmedi; resmi sonuç değildir.",
              "- Test A sağ (6/7) ve Test B sol/sağ (10/11): bant sayısı tutmadığı için kalibrasyon kurulmadı (elle eşleme "
              "kuralla yasak). Kalibrasyon notundaki \"elle eşleme tablosunu doldurun\" ifadesi uygulamanın standart "
              "mesajıdır; bu deneyde uygulanmadı."]
    else:
        lines += ["", f"### Not ({POSTHOC})", "",
                  "- Bu koşu için ayrıca elle inceleme notu yazılmadı; merdiven bant konumları yukarıda. Bant sayısı "
                  "eşitliği yine doğru eşlemeyi garanti etmez."]
    lines += ["", "### Uzman sistem (olası açıklamalar; kesin neden değil)", ""]
    for r in rows:
        if r["uzman_mesaji"] is None and r["uzman_aciklamalari"] is None:
            lines.append(f"- Test {r['test']}, {r['yari']}, {r['kalibrasyon']}: uzman sistem çalıştırılmadı (kalibrasyon yok).")
            continue
        lines.append(f"- Test {r['test']}, {r['yari']}, {r['kalibrasyon']}: {r['uzman_mesaji'] or ''} "
                     f"{r['uzman_aciklamalari'] or ''} {('Notlar: ' + r['uzman_notlari']) if r['uzman_notlari'] else ''}".rstrip())
    lines += ["", "## Notlar", "",
              f"- Sol M2'de fazla bant çıkarsa tabloda \"{LEAK_NOTE}\" diye işaretlidir; aralık değiştirilmedi.",
              "- Görünmeyen / eksik / birleşmiş bantlar için biyolojik açıklama yazılmadı (hipotez, kaynak gerekli).",
              "- Uyum puanı kesin doğruluk veya olasılık değildir; bulanık üyelikler model tercihidir.",
              "- λ/HindIII bu dizide 7 parça (6682 bp; ticari belgelerde 6557 + 125 bp) — açıklama ve kaynak ekipten bekleniyor.",
              "- Bant tabloları: test{A,B}_{sol,sag}_{local,linear}_bantlar.csv; özet JSON'lar aynı adla; bindirmeler test*_overlay.png."]
    (folder / "ozet.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


if __name__ == "__main__":
    raise SystemExit(main())
