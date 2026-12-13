"""Deney 6 script (classical vs DigestTwin U-Net (v2)) on a tiny synthetic GelGenie-like folder, no torch."""

from __future__ import annotations

import math
from dataclasses import replace
from pathlib import Path

import cv2
import numpy as np
import pandas as pd

from digesttwin.image.settings import load_image_config
from experiments import exp6_unet_klasik as exp6

BANDS = [(60, 66), (110, 116), (150, 156)]  # rows of the bands
LANES = [(40, 80), (120, 160), (200, 240)]  # columns of the lanes


def _pair(root: Path, dataset: str, img_dir: str, mask_dir: str, stem: str) -> None:
    img = np.full((220, 300), 25, np.uint8)
    mask = np.full((220, 300, 3), 255, np.uint8)  # white background, dark band (GelGenie colours)
    for x0, x1 in LANES:
        for y0, y1 in BANDS:
            img[y0:y1, x0:x1] = 230
            mask[y0:y1, x0:x1] = (40, 70, 120)
    for folder, data in ((img_dir, img), (mask_dir, mask)):
        (root / dataset / folder).mkdir(parents=True, exist_ok=True)
        cv2.imwrite(str(root / dataset / folder / f"{stem}.png"), data)


def _root(tmp_path: Path) -> Path:
    root = tmp_path / "gelgenie"
    _pair(root, "matthew_gels", "test_images", "test_masks", "105")  # seen before (sensitivity)
    _pair(root, "matthew_gels", "test_images", "test_masks", "200")
    _pair(root, "matthew_gels", "images", "masks", "999")  # U-Net training image: never used
    _pair(root, "nathan_gels", "test_images", "test_masks", "n1")  # seen before
    _pair(root, "external_gels", "images", "masks", "Picture3")  # seen before
    _pair(root, "external_gels", "images", "masks", "Picture9")
    return root


def _truth_predict(image: np.ndarray, tta: bool) -> np.ndarray:
    """Stand-in for the network: the bright synthetic bands are exactly the hand-drawn mask."""
    return image > 0.5


def test_only_unseen_images_are_selected(tmp_path: Path) -> None:
    chosen = exp6.select_pairs(_root(tmp_path))
    names = [(subset, p.dataset, p.image.stem) for subset, p in chosen]
    assert names == [(exp6.SUBSET_TEST, "matthew_gels", "105"), (exp6.SUBSET_TEST, "matthew_gels", "200"),
                     (exp6.SUBSET_TEST, "nathan_gels", "n1"), (exp6.SUBSET_EXTERNAL, "external_gels", "Picture3"),
                     (exp6.SUBSET_EXTERNAL, "external_gels", "Picture9")]
    assert [exp6.seen_before(p) for _, p in chosen] == [True, False, True, True, False]


def test_run_writes_per_image_summary_and_dice(tmp_path: Path) -> None:
    out = tmp_path / "out"
    out.mkdir()
    summary = exp6.run(_root(tmp_path), out, load_image_config(), _truth_predict)
    for name in ("per_image.csv", "summary.csv", "dice.csv", "ozet.md", "params.json", "kosular.log"):
        assert (out / name).is_file(), name
    per = pd.read_csv(out / "per_image.csv", encoding="utf-8-sig")
    assert len(per) == 5 * 3 and set(per["yontem"]) == set(exp6.METHODS)
    assert (per["hata"].fillna("") == "").all()
    assert set(per["bant_etiket"]) == {9} and set(per["serit_etiket"]) == {3}
    unet = per[per["yontem"] == "unet"]
    assert np.allclose(unet["dice"], 1.0)  # the stand-in mask equals the hand-drawn mask
    assert (unet["serit_bulunan"] == 3).all() and (unet["bant_TP"] == 9).all() and (unet["bant_FP"] == 0).all()
    assert per[per["yontem"] == "klasik"]["dice"].isna().all()
    groups = summary.groupby("alt_kume")["n_goruntu"].first().to_dict()
    assert groups == {exp6.SUBSET_TEST: 3, exp6.SUBSET_EXTERNAL: 2, exp6.TOTAL: 5, exp6.TOTAL_SENS: 2}
    row = summary[(summary["alt_kume"] == exp6.TOTAL) & (summary["yontem"] == "unet")].iloc[0]
    assert row["bant_F1"] == 1.0 and row["dice_toplam"] == 1.0
    assert pd.isna(summary[summary["yontem"] == "klasik"]["dice_toplam"]).all()
    text = (out / "ozet.md").read_text(encoding="utf-8")
    assert exp6.NOTE_A in text and exp6.NOTE_B in text and exp6.TOTAL_SENS in text
    assert "n=5" in (out / "kosular.log").read_text(encoding="utf-8")


def test_network_failure_is_reported_not_hidden(tmp_path: Path) -> None:
    def broken(image: np.ndarray, tta: bool) -> np.ndarray:
        raise MemoryError("bellek yetmedi")

    out = tmp_path / "out"
    out.mkdir()
    exp6.run(_root(tmp_path), out, load_image_config(), broken, limit=1)
    per = pd.read_csv(out / "per_image.csv", encoding="utf-8-sig").fillna({"hata": ""})
    assert (per[per["yontem"] == "klasik"]["hata"] == "").all()
    failed = per[per["yontem"] != "klasik"]
    assert failed["hata"].str.contains("MemoryError").all() and (failed["bant_FN"] == 9).all()


def test_waits_without_data(tmp_path: Path) -> None:
    out = tmp_path / "out"
    out.mkdir()
    assert exp6.run(tmp_path / "yok", out, load_image_config(), _truth_predict) is None
    assert (out / "DURUM.md").is_file()


def test_file_size_limit_is_lifted_only_for_the_experiment(tmp_path: Path) -> None:
    cfg = load_image_config()
    tiny = replace(cfg, limits=replace(cfg.limits, max_file_mb=1e-6))  # every file would be "too large"
    out = tmp_path / "out"
    out.mkdir()
    exp6.run(_root(tmp_path), out, tiny, _truth_predict, limit=1)
    per = pd.read_csv(out / "per_image.csv", encoding="utf-8-sig").fillna({"hata": ""})
    assert (per["hata"] == "").all()
    assert exp6.experiment_config(cfg).limits.max_pixels == cfg.limits.max_pixels
    assert math.isfinite(load_image_config().limits.max_file_mb)  # the app keeps a file-size limit
    assert exp6.NOTE_SIZE in (out / "ozet.md").read_text(encoding="utf-8")


def test_band_f1_and_holm() -> None:
    df = pd.DataFrame({"bant_TP": [3, 0, 0], "bant_FP": [1, 2, 0], "bant_FN": [1, 0, 0]})
    f1 = exp6.band_f1(df)
    assert f1[0] == 0.75 and f1[1] == 0.0 and np.isnan(f1[2])  # no label band and no detection: undefined
    assert exp6.holm([0.01, 0.04, None, 0.03]) == [0.03, 0.06, None, 0.06]


def test_wilcoxon_table_directions() -> None:
    rows = []
    for i in range(8):  # b better than a in every image, c equal to b
        for m, tp in (("klasik", 2), ("unet", 6), ("ara", 6)):
            rows.append({"alt_kume": exp6.SUBSET_TEST if i < 5 else exp6.SUBSET_EXTERNAL, "veri_seti": "v",
                         "goruntu": f"g{i}", "yontem": m, "bant_TP": tp + i % 2, "bant_FP": 1, "bant_FN": 8 - tp})
    stats = exp6.wilcoxon_table(pd.DataFrame(rows))
    assert len(stats) == 9 and list(stats["karsilastirma"].unique()) == ["a–b", "a–c", "b–c"]
    total_ab = stats[(stats["alt_kume"] == exp6.TOTAL) & (stats["karsilastirma"] == "a–b")].iloc[0]
    assert total_ab["n_cift"] == 8 and total_ab["y_iyi"] == 8 and total_ab["etki_r_rb"] == 1.0
    assert total_ab["p"] < 0.01 and total_ab["p_holm_9_test"] >= total_ab["p"]
    total_bc = stats[(stats["alt_kume"] == exp6.TOTAL) & (stats["karsilastirma"] == "b–c")].iloc[0]
    assert total_bc["esit"] == 8 and pd.isna(total_bc["p"]) and "test uygulanamaz" in total_bc["not"]


def test_stats_only_rewrites_summary_without_a_new_run(tmp_path: Path) -> None:
    out = tmp_path / "out"
    out.mkdir()
    assert exp6.stats_only(out) == 1  # nothing saved yet
    exp6.run(_root(tmp_path), out, load_image_config(), _truth_predict)
    before = (out / "per_image.csv").read_bytes()
    assert exp6.main(["--istatistik", "--out", str(out)]) == 0
    assert (out / "per_image.csv").read_bytes() == before  # no new run
    text = (out / "ozet.md").read_text(encoding="utf-8")
    for note in (exp6.NOTE_LANES, exp6.NOTE_RECALL, exp6.NOTE_DEFAULT, "Wilcoxon"):
        assert note in text
    assert (out / "wilcoxon.csv").is_file() and "istatistik" in (out / "kosular.log").read_text(encoding="utf-8")
