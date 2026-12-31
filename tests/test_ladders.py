"""Ladder loading: only entries with a real (non-TODO) source and valid bands are selectable."""

from __future__ import annotations

from pathlib import Path

import pytest

from digesttwin.exceptions import ConfigError
from digesttwin.gel.ladders import load_ladders

FIXTURE = Path(__file__).parent / "fixtures" / "test_ladder.yaml"


def test_fixture_is_marked_as_test_only() -> None:
    assert "sadece test, gerçek merdiven değil" in FIXTURE.read_text(encoding="utf-8")


def test_only_valid_sourced_ladder_is_selectable() -> None:
    catalog = load_ladders(FIXTURE)
    assert [lad.name for lad in catalog.ladders] == ["Test merdiveni (gerçek değil)", "TEST MERDİVENİ — gerçek değil (8 bant)"]
    assert catalog.ladders[0].bands_bp == (10000, 1000, 100)  # sorted largest first
    reasons = dict(catalog.skipped)
    assert "kaynak" in reasons["Kaynağı TODO merdiven"]
    assert "bands_bp" in reasons["Bantsız merdiven"]
    assert "pozitif tam sayı" in reasons["Bantları TODO merdiven"]
    assert "iki farklı bant" in reasons["Tek bantlı merdiven"]
    assert "TODO" in reasons["TODO"]
    assert catalog.get("Kaynağı TODO merdiven") is None


def test_project_ladders_all_have_a_real_source() -> None:
    # config/ladders.yaml is filled by the team from manufacturer documents; until then it is empty.
    for ladder in load_ladders().ladders:
        assert ladder.source.strip() and not ladder.source.strip().upper().startswith("TODO")


def test_unreadable_file_raises_config_error(tmp_path: Path) -> None:
    bad = tmp_path / "bad.yaml"
    bad.write_text("ladders: [unclosed", encoding="utf-8")
    with pytest.raises(ConfigError):
        load_ladders(bad)


def test_short_names_fit_the_virtual_gel_label() -> None:
    """Virtual gel lane names are wrapped at 14 characters, at most 3 lines: long ladder names get a "kisa_ad"."""
    import textwrap

    from digesttwin.gel.ladders import load_ladders

    for ladder in load_ladders().ladders:
        assert len(textwrap.wrap(ladder.gel_label, 14)) <= 3, ladder.name
    unbranded = load_ladders().get("100 bp merdiven, markası yazılmamış (1000-100 arası)")
    assert unbranded is not None and unbranded.gel_label == "100 bp merdiven"  # the menu keeps the full name
