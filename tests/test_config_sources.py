"""Sources added for two model preferences (2026-12-08, DigestTwin team): the values themselves must not change."""

from __future__ import annotations

from pathlib import Path

import yaml

from digesttwin.compare.fuzzy import load_fuzzy_config
from digesttwin.optimize.fitness import load_fitness_config

ROOT = Path(__file__).resolve().parents[1]


def test_visible_range_value_unchanged_and_sourced() -> None:
    cfg = load_fitness_config()
    assert (cfg.min_bp, cfg.max_bp) == (100, 10000)
    vr = yaml.safe_load((ROOT / "config" / "fitness.yaml").read_text(encoding="utf-8"))["visible_range"]
    assert "Model tercihi" in vr["note"] and "thermofisher.com" in vr["source"]
    assert "TODO" not in vr["note"] + vr["source"] and "kaynak bekliyor" not in vr["note"]


def test_matching_tolerance_value_unchanged_and_sourced() -> None:
    assert load_fuzzy_config().tolerance_pct == 10.0
    text = (ROOT / "config" / "fuzzy.yaml").read_text(encoding="utf-8")
    block = text[text.index("matching:"):text.index("tolerance_pct")]
    assert "PMID 6303153" in block and "model tercihi" in block and "kaynak bekliyor" not in block


def test_ui_method_notes_no_longer_say_source_pending() -> None:
    for name in ("tab2.py", "tab3.py"):
        assert "kaynak bekliyor" not in (ROOT / "ui" / name).read_text(encoding="utf-8"), name
