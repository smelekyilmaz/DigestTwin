"""sequence_io and enzymes: validation, stats, registry and catalogue loading."""

from __future__ import annotations

from pathlib import Path

import pytest

from digesttwin.enzymes import load_catalog, resolve_enzyme
from digesttwin.exceptions import ConfigError, EnzymeError, SequenceError
from digesttwin.models import END_3_OVERHANG, END_5_OVERHANG, END_BLUNT, LABEL_REFERENCE, SequenceRecord
from digesttwin.sequence_io import (
    load_fasta,
    load_registered,
    load_sequence_registry,
    parse_input,
    sequence_stats,
    validate_sequence,
)


def test_stats_counts_and_percentages() -> None:
    stats = sequence_stats("AACGTT")  # A2 C1 G1 T2 -> GC 2/6
    assert stats.counts == {"A": 2, "C": 1, "G": 1, "T": 2}
    assert stats.gc_percent == pytest.approx(100 * 2 / 6)
    assert stats.at_percent == pytest.approx(100 * 4 / 6)


def test_invalid_character_position_counts_cleaned_sequence() -> None:
    with pytest.raises(SequenceError, match=r"'X' \(konum 5\)"):
        validate_sequence("acgt\n xa")


def test_fasta_header_without_sequence() -> None:
    with pytest.raises(SequenceError, match="dizi satırı yok"):
        parse_input(">sadece_baslik\n")


def test_rna_u_is_rejected() -> None:
    with pytest.raises(SequenceError, match="'U'"):
        parse_input("ACGU")


def test_unknown_label_rejected() -> None:
    with pytest.raises(ValueError):
        SequenceRecord("x", "ACGT", "gerçek")


def test_load_fasta(tmp_path: Path) -> None:
    path = tmp_path / "x.fasta"
    path.write_text(">x\nACGT\nacgt\n", encoding="utf-8")
    assert load_fasta(path).sequence == "ACGTACGT"


def test_registry_offers_only_files_with_accession(tmp_path: Path) -> None:
    (tmp_path / "ok.fasta").write_text(">ok\nACGT\n", encoding="utf-8")
    (tmp_path / "noacc.fasta").write_text(">n\nACGT\n", encoding="utf-8")
    (tmp_path / "sequences.yaml").write_text(
        "sequences:\n"
        "  - {file: ok.fasta, name: Ornek, accession: TEST.1, download_date: '2026-12-07', source: test}\n"
        "  - {file: noacc.fasta, name: N, accession: 'TODO: Merve', download_date: '', source: ''}\n"
        "  - {file: missing.fasta, name: M, accession: TEST.2, download_date: '', source: ''}\n",
        encoding="utf-8",
    )
    entries = load_sequence_registry(tmp_path / "sequences.yaml")
    assert [e.accession for e in entries] == ["TEST.1"]
    record = load_registered(entries[0])
    assert record.source_label == LABEL_REFERENCE
    assert "TEST.1" in record.name


def test_project_registry_loads() -> None:
    root = Path(__file__).resolve().parents[1]
    assert isinstance(load_sequence_registry(root / "data" / "sequences" / "sequences.yaml"), list)


def test_project_catalog_has_ten_enzymes_from_bio_restriction() -> None:
    catalog = load_catalog()  # prototype catalogue (team decision 2026-12-08); may change later
    assert catalog.names == ["XbaI", "SmaI", "EcoRI", "BamHI", "HindIII", "PstI", "SalI", "XhoI", "NotI", "KpnI"]
    assert catalog.missing_entries == ()
    assert all(e.source and not e.source.upper().startswith("TODO") for e in catalog.enzymes)
    xbai, smai = catalog.enzymes[:2]
    # Read from Bio.Restriction, not typed by hand:
    assert (xbai.site, xbai.cut_notation, xbai.end_type) == ("TCTAGA", "T^CTAG_A", END_5_OVERHANG)
    assert (smai.site, smai.cut_notation, smai.end_type) == ("CCCGGG", "CCC^_GGG", END_BLUNT)


def test_end_types() -> None:
    from digesttwin.enzymes import end_type

    assert end_type(resolve_enzyme("KpnI")) == END_3_OVERHANG


def _write_catalog(tmp_path: Path, names: list[str]) -> Path:
    path = tmp_path / "enzymes.yaml"
    body = "".join(f"  - name: \"{n}\"\n    source: test\n" for n in names)
    path.write_text(f"source: test\nenzymes:\n{body}", encoding="utf-8")
    return path


def test_catalog_unknown_name_is_config_error(tmp_path: Path) -> None:
    with pytest.raises(ConfigError, match="kayıt 2"):
        load_catalog(_write_catalog(tmp_path, ["EcoRI", "NoSuchEnzyme"]))


def test_catalog_rejects_enzyme_cutting_twice(tmp_path: Path) -> None:
    with pytest.raises(ConfigError, match="iki kez"):
        load_catalog(_write_catalog(tmp_path, ["BaeI"]))


def test_catalog_rejects_duplicates(tmp_path: Path) -> None:
    with pytest.raises(ConfigError, match="birden fazla"):
        load_catalog(_write_catalog(tmp_path, ["EcoRI", "EcoRI"]))


@pytest.mark.parametrize("name", ["", "Analysis", "RestrictionType", "__class__", "Eco RI"])
def test_resolve_rejects_non_enzyme_names(name: str) -> None:
    with pytest.raises(EnzymeError):
        resolve_enzyme(name)


def test_experiments_use_only_the_original_references() -> None:
    """Exhibition sequences ("deneylerde_kullan: false") stay selectable in Module 01 but never enter the experiments."""
    from digesttwin.sequence_io import experiment_sequences

    registry = Path(__file__).resolve().parents[1] / "data" / "sequences" / "sequences.yaml"
    used = sorted(e.accession for e in experiment_sequences(registry))
    assert used == ["NC_001416.1", "NEB pBR322 (09-MAY-2008)", "NEB pUC19 (09-MAY-2008)"]
    offered = {e.accession for e in load_sequence_registry(registry)}
    assert {"X81837.1", "MW286254.1", "OQ538031.1", "NG_008731.1:63335-64156",
            "NG_008731.1:63335-64156, g.63980G>A"} <= offered
