"""Deney 1 extension: Module 01 vs NEB restriction maps and "Location of Sites" documents
(data/references/neb_harita_kesimleri.yaml; the NEB files themselves are not in the repository).

NEB maps list only enzymes that cut once or twice (+ a "no sites" list); an unlisted enzyme is "referans yok".
Map coordinate = cut position on the top strand = last base before the cut. "Location of Sites" coordinate =
first base of the recognition site; converted with + fst5 - 1 (checked by hand in the yaml)."""

from __future__ import annotations

import re
from pathlib import Path

import pandas as pd
import pytest
import yaml
from Bio.Restriction import AllEnzymes

from digesttwin.digest import digest
from digesttwin.sequence_io import load_fasta, load_sequence_registry
from experiments import exp1_nebcutter

ROOT = Path(__file__).resolve().parents[1]
SEQ = ROOT / "data" / "sequences"
MAPS = yaml.safe_load((ROOT / "data" / "references" / "neb_harita_kesimleri.yaml").read_text(encoding="utf-8"))
ORIGINALS = {"pUC19_NEB.fasta": "puc19fsa.txt", "pBR322_NEB.fasta": "pBR322fsa.txt"}


def _cuts(dna: str, enzymes: list[str]) -> list[int]:
    d = MAPS["dizi"][dna]
    return [c.position for c in digest(load_fasta(SEQ / d["dna_dosyasi"]).sequence, enzymes, d["topoloji"] == "halkasal").cut_sites]


@pytest.mark.parametrize("dna", ["pUC19", "pBR322", "lambda"])
def test_map_single_and_double_cutters_match_module01(dna: str) -> None:
    listed = {e: v for e, v in MAPS["dizi"][dna]["enzim"].items() if v["durum"] == "koordinat"}
    assert listed  # the map gives coordinates for some of our enzymes
    for enzyme, v in listed.items():
        assert _cuts(dna, [enzyme]) == v["konumlar"], (dna, enzyme)
    for enzyme in (e for e, v in MAPS["dizi"][dna]["enzim"].items() if v["durum"] == "kesim_yok"):
        assert _cuts(dna, [enzyme]) == [], (dna, enzyme)


def test_unique_sites_of_puc19_and_pbr322() -> None:
    # explicit values read from the NEB maps (pUC19 MCS; pBR322 unique sites)
    assert {e: _cuts("pUC19", [e]) for e in ("EcoRI", "KpnI", "SmaI", "BamHI", "XbaI", "SalI", "PstI", "HindIII")} == {
        "EcoRI": [396], "KpnI": [412], "SmaI": [414], "BamHI": [417], "XbaI": [423], "SalI": [429], "PstI": [439], "HindIII": [447]}
    assert {e: _cuts("pBR322", [e]) for e in ("HindIII", "BamHI", "SalI", "PstI", "EcoRI")} == {
        "HindIII": [29], "BamHI": [375], "SalI": [651], "PstI": [3611], "EcoRI": [4359]}  # EcoRI site spans the circle junction


def test_every_map_covers_all_ten_enzymes_and_unlisted_is_not_guessed() -> None:
    catalogue = {e["name"] for e in yaml.safe_load((ROOT / "config" / "enzymes.yaml").read_text(encoding="utf-8"))["enzymes"]}
    for d in MAPS["dizi"].values():
        assert set(d["enzim"]) == catalogue
        for v in d["enzim"].values():
            assert v["durum"] in exp1_nebcutter.MAP_STATES
            assert ("konumlar" in v) == (v["durum"] == "koordinat")
    # the PDF maps carry a "no sites" list: every one of our enzymes is covered for the plasmids, not for λ
    assert all(v["durum"] != "harita_listelemiyor" for dna in ("pUC19", "pBR322") for v in MAPS["dizi"][dna]["enzim"].values())
    assert {e for e, v in MAPS["dizi"]["lambda"]["enzim"].items() if v["durum"] == "harita_listelemiyor"} == {
        "SmaI", "EcoRI", "BamHI", "HindIII", "PstI"}


@pytest.mark.parametrize("dna", ["pUC19", "pBR322"])
def test_location_of_sites_matches_module01_after_conversion(dna: str) -> None:
    for enzyme, v in MAPS["dizi"][dna]["enzim"].items():
        fst5 = AllEnzymes.get(enzyme).fst5
        assert v["sites"] == [p + fst5 - 1 for p in v["sites_ham"]], (dna, enzyme)  # first base of site -> last base before cut
        assert _cuts(dna, [enzyme]) == v["sites"], (dna, enzyme)
        assert v["sites"] == v.get("konumlar", []), (dna, enzyme)  # the two NEB documents agree


def test_location_of_sites_convention_examples() -> None:
    # hand-checked: the document's number is where the recognition site starts, not the cut
    seq = load_fasta(SEQ / "pUC19_NEB.fasta").sequence
    assert seq[408 - 1:408 - 1 + 6] == "GGTACC" and seq[412 - 1:412 - 1 + 6] == "CCCGGG" and seq[435 - 1:435 - 1 + 6] == "CTGCAG"
    p = MAPS["dizi"]["pUC19"]["enzim"]
    assert (p["KpnI"]["sites_ham"], p["KpnI"]["konumlar"]) == ([408], [412])
    assert (p["SmaI"]["sites_ham"], p["SmaI"]["konumlar"]) == ([412], [414])
    assert (p["PstI"]["sites_ham"], p["PstI"]["konumlar"]) == ([435], [439])


def test_puc19_genbank_reference() -> None:
    entry = next(e for e in yaml.safe_load((SEQ / "sequences.yaml").read_text(encoding="utf-8"))["sequences"]
                 if e["file"] == "pUC19_NEB.fasta")
    assert "L09137" in entry["genbank_notu"] and "TODO" not in entry["genbank_notu"] and "puc19gbk.txt" in entry["genbank_notu_kaynagi"]
    gbk = ROOT / MAPS["dizi"]["pUC19"]["genbank_dosyasi"]
    if not gbk.is_file():
        pytest.skip("NEB GenBank dosyası depoda yok (telif; URL + sha256 YAML'da).")
    text = gbk.read_text(encoding="utf-8")
    assert "COMMENT     See also GenBank accession L09137." in text
    assert re.sub(r"[^acgt]", "", text.split("ORIGIN", 1)[1]).upper() == load_fasta(SEQ / "pUC19_NEB.fasta").sequence


@pytest.mark.parametrize("name", list(ORIGINALS))
def test_neb_fasta_copy_length_and_topology(name: str) -> None:
    header = (SEQ / name).read_text(encoding="utf-8").splitlines()[0]
    length = int(re.search(r"\[length=(\d+)\]", header).group(1))
    assert "[topology=circular]" in header
    assert len(load_fasta(SEQ / name).sequence) == length == {"pUC19_NEB.fasta": 2686, "pBR322_NEB.fasta": 4361}[name]
    original = ROOT / "data" / "references" / "neb" / ORIGINALS[name]
    if original.is_file():
        assert original.read_bytes() == (SEQ / name).read_bytes()
    entry = next(e for e in load_sequence_registry(SEQ / "sequences.yaml") if e.file.name == name)
    assert "neb.com" in entry.source


def test_scenario_csv_agrees_with_the_map_extraction() -> None:
    df = pd.read_csv(ROOT / "data" / "exp1_scenarios.csv", dtype=str).fillna("")
    maps = df[df["kaynak"] == "NEB harita PDF"]
    sites = df[df["kaynak"] == "NEB Location of Sites PDF"]
    assert len(maps) >= 20 and len(sites) >= 20 and (df["kaynak"] == "NEBcutter V3").any()  # the S1 NEBcutter row stays
    assert set(df["kaynak"]) == {"NEBcutter V3", "NEB harita PDF", "NEB Location of Sites PDF"}
    assert set(sites["dna_dosyasi"]) == {"pUC19_NEB.fasta", "pBR322_NEB.fasta"}  # no "Location of Sites" document for λ
    by_file = {d["dna_dosyasi"]: d for d in MAPS["dizi"].values()}
    for _, row in maps.iterrows():
        d = by_file[row["dna_dosyasi"]]
        states = [d["enzim"][e]["durum"] for e in row["enzimler"].split(";")]
        if "harita_listelemiyor" in states:
            assert row["harita_durumu"] == "harita_listelemiyor" and row["harita_kesim_konumlari"] == ""
        else:
            pos = sorted({p for e in row["enzimler"].split(";") for p in d["enzim"][e].get("konumlar", [])})
            assert row["harita_kesim_konumlari"] == ";".join(map(str, pos))
    for _, row in sites.iterrows():
        d = by_file[row["dna_dosyasi"]]
        pos = sorted({p for e in row["enzimler"].split(";") for p in d["enzim"][e]["sites"]})
        assert row["harita_kesim_konumlari"] == ";".join(map(str, pos))
        assert row["harita_durumu"] == ("koordinat" if pos else "kesim_yok")
    strain = maps[maps["bilinen_fark"] != ""]
    assert set(strain["dna_dosyasi"]) == {"lambda_NC_001416.1.fasta"} and strain["enzimler"].str.contains("HindIII").all()


def test_exp1_map_rows(tmp_path: Path) -> None:
    fasta = tmp_path / "t.fasta"
    fasta.write_text(">t\nAAAATCTAGAAAAA\n", encoding="utf-8")  # XbaI: last base before the cut = 5
    base = {"dna_dosyasi": str(fasta), "topoloji": "dogrusal", "kaynak": "NEB harita PDF", "harita_dosyasi": "x", "giren_kisi": "test"}
    rows = [dict(base, senaryo="A", enzimler="XbaI", harita_durumu="koordinat", harita_kesim_konumlari="5", harita_konum_tanimi="onceki_baz_1"),
            dict(base, senaryo="B", enzimler="XbaI", harita_durumu="koordinat", harita_kesim_konumlari="7", harita_konum_tanimi="onceki_baz_1"),
            dict(base, senaryo="C", enzimler="NotI", harita_durumu="kesim_yok"),
            dict(base, senaryo="D", enzimler="EcoRI", harita_durumu="harita_listelemiyor", bilinen_fark="tür farkı")]
    csv = tmp_path / "s.csv"
    pd.DataFrame(rows).to_csv(csv, index=False)
    assert exp1_nebcutter.main(["--csv", str(csv), "--out", str(tmp_path / "o")]) == 0
    out = pd.read_csv(tmp_path / "o" / "comparison.csv", encoding="utf-8-sig").set_index("senaryo")["sonuc"].to_dict()
    assert out == {"A": "uyuşuyor", "B": "uyuşmuyor", "C": "uyuşuyor", "D": "referans yok; bilinen tür farkı"}
