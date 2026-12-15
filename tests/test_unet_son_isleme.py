"""Post-processing selection (val) and Deney 6d scripts on a tiny synthetic GelGenie-like folder, no torch."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from digesttwin.image.settings import load_image_config
from digesttwin.image.unet_post import OFF, PostSettings
from experiments import exp6_unet_klasik as exp6
from experiments import exp6d_son_isleme as exp6d
from experiments import unet_son_isleme_secimi as sel
from tests.test_exp6_unet_klasik import _pair, _root

MODEL = {"dosya": "models/sahte.pt", "sha256": "a" * 64}


def _prob(image: np.ndarray, tta: bool) -> np.ndarray:
    """Stand-in for the network: the network input itself as a probability (bright bands ~ 1)."""
    return np.asarray(image, dtype=np.float32)


def _with_val(tmp_path: Path) -> Path:
    root = _root(tmp_path)
    _pair(root, "matthew_gels", "val_images", "val_masks", "v1")
    _pair(root, "stella_gels_for_finetuning", "val_images", "val_masks", "v2")
    _pair(root, "external_gels", "val_images", "val_masks", "x")  # not one of the 5 folders: never used
    return root


def test_grid_is_the_fixed_50_settings() -> None:
    g = sel.grid()
    assert len(g) == 50 and len(set(g)) == 50
    assert g[0] == OFF and sum(not p.split for p in g) == 5
    assert {p.min_area_px for p in g} == {0, 10, 20, 40, 80}


def _table(f1s: dict[PostSettings, float]) -> pd.DataFrame:
    return pd.DataFrame([{**p.as_dict(), "bant_F1": f} for p, f in f1s.items()])


def test_rule_small_gain_keeps_no_post_processing() -> None:
    better = PostSettings(10)
    chosen, reason = sel.choose(_table({OFF: 0.600, better: 0.604}))
    assert chosen == OFF and "son işleme yok" in reason
    chosen, _ = sel.choose(_table({OFF: 0.600, better: 0.606}))
    assert chosen == better


def test_rule_ties_go_to_the_simpler_setting() -> None:
    a, b, c = PostSettings(40), PostSettings(10), PostSettings(10, True, 0.2, 5)
    assert sel.choose(_table({OFF: 0.5, a: 0.6, b: 0.6, c: 0.6}))[0] == b  # no split, smaller area
    d, e = PostSettings(0, True, 0.05, 3), PostSettings(0, True, 0.20, 8)
    assert sel.choose(_table({OFF: 0.5, d: 0.6, e: 0.6}))[0] == e  # more conservative split


def test_only_val_images_of_the_5_folders_are_used(tmp_path: Path) -> None:
    pairs = sel.val_pairs(_with_val(tmp_path))
    assert [(p.dataset, p.image.stem) for p in pairs] == [("matthew_gels", "v1"), ("stella_gels_for_finetuning", "v2")]


def test_selection_run_writes_choice(tmp_path: Path) -> None:
    out = tmp_path / "secim"
    out.mkdir()
    result = sel.run(_with_val(tmp_path), out, load_image_config(), _prob, 0.5, MODEL)
    for name in ("per_image.csv", "izgara.csv", "secim.json", "ozet.md", "params.json", "kosular.log"):
        assert (out / name).is_file(), name
    grid = pd.read_csv(out / "izgara.csv", encoding="utf-8-sig")
    assert len(grid) == 50 and (grid["bant_F1"] == 1.0).all()  # clean synthetic bands: every setting is perfect
    saved = json.loads((out / "secim.json").read_text(encoding="utf-8"))
    assert saved == result and saved["secilen"] == OFF.as_dict()  # no gain -> no post-processing
    assert saved["model"] == MODEL and saved["n_goruntu"] == 2 and saved["hata_sayisi"] == 0
    assert sel.NOTE_VAL in (out / "ozet.md").read_text(encoding="utf-8")


def _selection_file(tmp_path: Path, post: PostSettings, sha: str = MODEL["sha256"], limit=None) -> Path:
    path = tmp_path / "secim.json"
    path.write_text(json.dumps({"secilen": post.as_dict(), "gerekce": "test", "n_goruntu": 47,
                                "model": {**MODEL, "sha256": sha}, "sinirli_kosu": limit}), encoding="utf-8")
    return path


def test_selection_must_belong_to_the_same_model(tmp_path: Path) -> None:
    post = PostSettings(10)
    assert exp6d.load_selection(MODEL["sha256"], _selection_file(tmp_path, post))[0] == post
    with pytest.raises(ValueError, match="SHA-256"):
        exp6d.load_selection("b" * 64, _selection_file(tmp_path, post))
    with pytest.raises(ValueError, match="sınırlı"):
        exp6d.load_selection(MODEL["sha256"], _selection_file(tmp_path, post, limit=3))
    with pytest.raises(FileNotFoundError):
        exp6d.load_selection(MODEL["sha256"], tmp_path / "yok.json")


def test_exp6d_reproduces_deney6_and_adds_d(tmp_path: Path) -> None:
    root, cfg = _root(tmp_path), load_image_config()
    saved = tmp_path / "exp6"
    saved.mkdir()
    exp6.run(root, saved, cfg, lambda im, tta: _prob(im, tta) > 0.5)
    out = tmp_path / "out"
    out.mkdir()
    post = PostSettings(20, True, 0.1, 3)
    choice = {"secilen": post.as_dict(), "gerekce": "test", "n_goruntu": 47}
    summary = exp6d.run(root, out, cfg, _prob, 0.5, post, choice, MODEL, saved / "per_image.csv")
    per = pd.read_csv(out / "per_image.csv", encoding="utf-8-sig").fillna({"hata": ""})
    assert len(per) == 5 * 4 and set(per["yontem"]) == set(exp6d.METHODS)
    assert (per["hata"] == "").all()
    d = per[per["yontem"] == "son_isleme"]
    assert (d["bant_TP"] == 9).all() and (d["bant_FP"] == 0).all() and np.allclose(d["dice"], 1.0)
    assert set(summary["yontem"]) == set(exp6d.METHODS)
    params = json.loads((out / "params.json").read_text(encoding="utf-8"))["parametreler"]
    assert params["tekrar_kontrolu"]["sonuc"] is True
    stats = pd.read_csv(out / "wilcoxon.csv", encoding="utf-8-sig")
    assert list(stats["karsilastirma"].unique()) == ["a–b", "a–c", "b–c", "b–d", "a–d"]
    assert "p_holm_15_test" in stats.columns
    text = (out / "ozet.md").read_text(encoding="utf-8")
    assert "Holm, 15 test" in text and post.label() in text and sel.NOTE_VAL in text
    assert "kayıtlı Deney 6 sonucu ile aynı" in text


def test_exp6d_detects_a_difference_from_deney6(tmp_path: Path) -> None:
    root, cfg = _root(tmp_path), load_image_config()
    saved = tmp_path / "exp6"
    saved.mkdir()
    exp6.run(root, saved, cfg, lambda im, tta: np.zeros(im.shape, bool))  # a different "network"
    out = tmp_path / "out"
    out.mkdir()
    exp6d.run(root, out, cfg, _prob, 0.5, OFF, {"gerekce": "test", "n_goruntu": 47}, MODEL, saved / "per_image.csv")
    check = json.loads((out / "params.json").read_text(encoding="utf-8"))["parametreler"]["tekrar_kontrolu"]
    assert check["sonuc"] is False and "farklı" in check["aciklama"]


def test_exp6d_network_failure_is_reported(tmp_path: Path) -> None:
    def broken(image: np.ndarray, tta: bool) -> np.ndarray:
        raise MemoryError("bellek yetmedi")

    out = tmp_path / "out"
    out.mkdir()
    exp6d.run(_root(tmp_path), out, load_image_config(), broken, 0.5, OFF, {"gerekce": "t", "n_goruntu": 1}, MODEL,
              None, limit=1)
    per = pd.read_csv(out / "per_image.csv", encoding="utf-8-sig").fillna({"hata": ""})
    assert (per[per["yontem"] == "klasik"]["hata"] == "").all()
    assert per[per["yontem"] != "klasik"]["hata"].str.contains("MemoryError|olasılık").all()


def test_tied_best_settings_are_named_and_ordered_like_the_rule() -> None:
    a3, a5 = PostSettings(0, True, 0.1, 3), PostSettings(0, True, 0.1, 5)
    table = _table({OFF: 0.6935, a3: 0.6981, a5: 0.6981})  # gain 0.0046 < 0.005
    chosen, reason = sel.choose(table)
    assert chosen == OFF and "2 ayar eşit" in reason and a5.label() in reason and a3.label() not in reason
    first = PostSettings.from_dict(sel.ordered(table).iloc[0].to_dict())
    assert first == a5  # the table's first row is the setting named in the reason


def test_rewrite_keeps_the_choice_and_marks_ties(tmp_path: Path) -> None:
    out = tmp_path / "secim"
    out.mkdir()
    assert sel.rewrite(out) == 1  # nothing saved yet
    sel.run(_with_val(tmp_path), out, load_image_config(), _prob, 0.5, MODEL)
    grid_before = (out / "izgara.csv").read_bytes()
    assert sel.main(["--yeniden-yaz", "--out", str(out)]) == 0
    assert (out / "izgara.csv").read_bytes() == grid_before
    saved = json.loads((out / "secim.json").read_text(encoding="utf-8"))
    assert saved["secilen"] == OFF.as_dict() and "50 ayar eşit" in saved["gerekce"] and "yeniden_yazim" in saved
    text = (out / "ozet.md").read_text(encoding="utf-8")
    assert "koşu tekrarlanmadı" in text and "| 1.000 = |" in text
