"""Experiment scripts in quick mode: they run, write the expected files, and never crash without data."""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import pytest

from experiments import ablation, catalogs, exp1_nebcutter, exp4_ga_scaling, exp5_end_to_end, exp23_gel_detection, make_figures


def _params(folder: Path) -> dict:
    data = json.loads((folder / "params.json").read_text(encoding="utf-8"))
    assert data["veri_etiketi"] and data["ortam"]["paketler"]["deap"] and data["ortam"]["tarih"]
    return data


def test_catalog_rule_is_deterministic_and_nested() -> None:
    a, b = catalogs.build(0), catalogs.build(0)
    assert a == b and [len(a[n]) for n in (10, 25, 40)] == [10, 25, 40]
    assert a[40][:25] == a[25] and a[25][:10] == a[10]
    assert catalogs.load(10) == a[10]  # committed experiment catalogue matches the documented rule
    assert "proje kataloğu değil" in (catalogs.CATALOG_DIR / "catalog_10.yaml").read_text(encoding="utf-8")


def test_exp4_quick(tmp_path: Path) -> None:
    assert exp4_ga_scaling.main(["--quick", "--out", str(tmp_path)]) == 0
    for name in ("runs.csv", "summary.csv", "wilcoxon.csv", "convergence.csv", "fig_convergence.png", "fig_optimum_rate.png"):
        assert (tmp_path / name).is_file(), name
    summary = pd.read_csv(tmp_path / "summary.csv", encoding="utf-8-sig")
    assert set(summary["yontem"]) == {"Tam arama", "GA", "Rastgele arama"}
    exhaustive = summary[summary["yontem"] == "Tam arama"]
    assert (exhaustive["optimum_bulma_orani"] == 1).all() and (exhaustive["fark_ort"] == 0).all()
    assert (summary["fark_ort"] >= -1e-12).all()  # nobody beats the exhaustive optimum
    # registered reference sequences (data/sequences/sequences.yaml) join the synthetic ones when present
    assert _params(tmp_path)["veri_etiketi"] in {"sentetik", "referans+sentetik"}
    w = pd.read_csv(tmp_path / "wilcoxon.csv", encoding="utf-8-sig")
    assert {"n_cift", "n_test", "eslestirme", "etki_r_rb"} <= set(w.columns)
    assert exp4_ga_scaling.main(["--stats-only", "--out", str(tmp_path)]) == 0  # recompute from runs.csv
    pd.testing.assert_frame_equal(w, pd.read_csv(tmp_path / "wilcoxon.csv", encoding="utf-8-sig"))


def test_rank_biserial_effect_size() -> None:
    import numpy as np
    assert exp4_ga_scaling.rank_biserial(np.array([0.1, 0.2, 0.0])) == 1.0  # ties dropped, GA always better
    assert exp4_ga_scaling.rank_biserial(np.array([0.1, -0.1])) == 0.0
    assert exp4_ga_scaling.rank_biserial(np.array([0.0, 0.0])) is None


def test_exp23_quick(tmp_path: Path) -> None:
    assert exp23_gel_detection.main(["--quick", "--out", str(tmp_path)]) == 0
    for name in ("grid.csv", "summary.csv", "fig_f1_heatmap.png", "fig_bp_error_heatmap.png", "fig_robustness.png", "real_DURUM.md"):
        assert (tmp_path / name).is_file(), name
    assert "gerçek veri bekleniyor" in (tmp_path / "real_DURUM.md").read_text(encoding="utf-8")
    grid = pd.read_csv(tmp_path / "grid.csv", encoding="utf-8-sig")
    assert set(grid["veri_etiketi"]) == {"sentetik"} and len(grid) == 4


def test_ablation_quick(tmp_path: Path) -> None:
    assert ablation.main(["--quick", "--out", str(tmp_path)]) == 0
    stats = pd.read_csv(tmp_path / "fuzzy_vs_threshold_stats.csv", encoding="utf-8-sig")
    assert set(stats["yontem"]) == {"Bulanık mantık", "Basit eşik"}
    fuzzy_missing = stats[(stats["bozulma"] == "eksik_bant") & (stats["yontem"] == "Bulanık mantık")].iloc[0]
    assert fuzzy_missing["spearman_rho"] < 0  # more missing bands -> lower score
    cal = pd.read_csv(tmp_path / "calibration_ablation_summary.csv", encoding="utf-8-sig")
    assert (cal["kalibrasyonlu_medyan"] < cal["kalibrasyonsuz_medyan"]).all()


def test_exp1_waits_for_data_and_compares_filled_rows(tmp_path: Path) -> None:
    empty = tmp_path / "empty"
    no_rows = tmp_path / "none.csv"  # the real data/exp1_scenarios.csv may already hold filled rows
    no_rows.write_text(",".join(exp1_nebcutter.REQUIRED) + "\n", encoding="utf-8")
    assert exp1_nebcutter.main(["--csv", str(no_rows), "--out", str(empty)]) == 0
    assert "veri bekleniyor" in (empty / "DURUM.md").read_text(encoding="utf-8")
    # filled row with a SYNTHETIC test sequence: XbaI cuts after base 5 (search() = 6)
    fasta = tmp_path / "t.fasta"
    fasta.write_text(">t\nAAAATCTAGAAAAA\n", encoding="utf-8")
    csv = tmp_path / "s.csv"
    pd.DataFrame([{"senaryo": "T1", "dna_dosyasi": str(fasta), "enzimler": "XbaI", "topoloji": "dogrusal",
                   "nebcutter_parcalar": "9;5", "nebcutter_kesim_konumlari": "6", "nebcutter_konum_tanimi": "sonraki_baz_1",
                   "nebcutter_erisim_tarihi": "test", "giren_kisi": "test"}]).to_csv(csv, index=False)
    out = tmp_path / "filled"
    assert exp1_nebcutter.main(["--csv", str(csv), "--out", str(out)]) == 0
    row = pd.read_csv(out / "comparison.csv", encoding="utf-8-sig").iloc[0]
    assert bool(row["tam_uyusma"]) and row["parca_uyusma_orani"] == 1.0 and bool(row["konum_tam_uyusma"])
    # stale outputs never look current: a filled run removes "veri bekleniyor", an empty run removes the old table
    (out / "DURUM.md").write_text("veri bekleniyor", encoding="utf-8")
    assert exp1_nebcutter.main(["--csv", str(csv), "--out", str(out)]) == 0 and not (out / "DURUM.md").exists()
    assert exp1_nebcutter.main(["--csv", str(no_rows), "--out", str(out)]) == 0 and not (out / "comparison.csv").exists()


def test_exp1_position_definitions() -> None:
    assert exp1_nebcutter.to_digesttwin_positions([6], "sonraki_baz_1", 14, False) == [5]
    assert exp1_nebcutter.to_digesttwin_positions([1], "sonraki_baz_1", 14, True) == [14]  # junction
    with pytest.raises(ValueError):
        exp1_nebcutter.to_digesttwin_positions([1], "bilinmiyor", 14, False)


def test_exp5_synthetic_demo_without_cases(tmp_path: Path) -> None:
    assert exp5_end_to_end.main(["--out", str(tmp_path)]) == 0
    cases = pd.read_csv(tmp_path / "cases.csv", encoding="utf-8-sig")
    assert cases["veri_etiketi"].iloc[0] == "sentetik — makale bulgusu değil"
    assert cases["puan"].iloc[0] >= 85 and (tmp_path / "rapor_sentetik_demo.html").is_file()
    assert any("veri bekleniyor" in n for n in _params(tmp_path)["notlar"])


def test_make_figures(tmp_path: Path) -> None:
    res = tmp_path / "results"
    assert ablation.main(["--quick", "--out", str(res / "ablation")]) == 0
    out = tmp_path / "paper"
    assert make_figures.main(["--results", str(res), "--out", str(out)]) == 0
    assert (out / "tablo_ablasyon_bulanik.md").is_file() and (out / "sekil_ablasyon_ayirt_edicilik.png").is_file()
    missing = json.loads((out / "params.json").read_text(encoding="utf-8"))["parametreler"]["eksik"]
    assert "exp4/summary.csv" in missing  # absent inputs are listed, not invented


def test_exp3_real_waits_without_gelgenie_images(tmp_path: Path, monkeypatch) -> None:
    from experiments import exp3_real_calibration as exp3r
    monkeypatch.setattr(exp3r, "SET_DIR", tmp_path / "yok")
    (tmp_path / "out").mkdir()
    (tmp_path / "out" / "summary.csv").write_text("eski", encoding="utf-8")  # stale result must not look current
    assert exp3r.main(["--out", str(tmp_path / "out")]) == 0
    assert "veri bekleniyor" in (tmp_path / "out" / "DURUM.md").read_text(encoding="utf-8")
    assert not (tmp_path / "out" / "summary.csv").exists()


def test_exp3_real_measure_rules() -> None:
    """Hand-made lane lists: count mismatch is never paired; local interpolation is exact on an identical lane."""
    from digesttwin.gel.ladders import Ladder
    from digesttwin.image.settings import ImageConfig
    from experiments import exp3_real_calibration as exp3r
    ladder = Ladder("test (sahte)", (1000, 500, 200, 100), "test")
    cfg = ImageConfig()
    same = [10.0, 40.0, 80.0, 110.0]
    row, bands = exp3r.measure("x", [same, [12.0, 40.0, 80.0]], ladder, "local", cfg)  # second lane: 3 bands
    assert row["durum"] == "eşleme yapılamadı" and exp3r.REASON_COUNT in row["neden"] and bands == []
    row, bands = exp3r.measure("x", [same, [5.0, 40.0, 80.0, 110.0], list(same)], ladder, "local", cfg)
    assert row["durum"] == "ölçüldü" and (row["kalibrasyon_seridi"], row["bilinmeyen_serit"]) == (1, 2)
    # band at y=5 is above the calibrated range: no bp, counted; the rest are exact (identical positions)
    assert bands[0]["tahmini_bp"] is None and row["kalibrasyon_disi"] == 1 and row["hata_maks_mutlak_yuzde"] == 0.0
