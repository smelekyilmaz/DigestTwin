"""λ/HindIII 7 vs 8 fragments: NC_001416.1 is wild type; commercial markers (λ cI857ind1 Sam7) have an extra
HindIII site at 37584 (NEB lambda map). Checked with Module 01 on the unchanged sequence; no mutant sequence is made."""

from __future__ import annotations

import math
from pathlib import Path

import pytest
import yaml
from streamlit.testing.v1 import AppTest

from digesttwin.digest import digest
from digesttwin.sequence_io import load_fasta, load_sequence_registry
from tests.nav import open_module_01
from ui.tab1 import INPUT_REFERENCE

ROOT = Path(__file__).resolve().parents[1]
LAMBDA = ROOT / "data" / "sequences" / "lambda_NC_001416.1.fasta"
REGISTRY = ROOT / "data" / "sequences" / "sequences.yaml"
IND1_SITE = 37584  # NEB lambda map: new HindIII site in cI857ind1 (top-strand cut coordinate)
NEB_MAP = "lambda_map.pdf"

pytestmark = pytest.mark.skipif(not LAMBDA.is_file(), reason="λ FASTA yok (data/sequences/).")


def test_6682_fragment_contains_the_ind1_site_and_splits_into_125_and_6557() -> None:
    d = digest(load_fasta(LAMBDA).sequence, ["HindIII"], False)
    assert [c.position for c in d.cut_sites] == [23130, 25157, 27479, 36895, 37459, 44141]  # wild type: 6 cuts, 7 fragments
    frag = next(f for f in d.fragments if f.length == 6682)
    assert (frag.start, frag.end) == (37460, 44141)
    assert frag.start <= IND1_SITE <= frag.end
    assert IND1_SITE - frag.start + 1 == 125 and frag.end - IND1_SITE == 6557
    assert abs(math.log10(6682 / 6557)) < 0.02  # below the co-migration threshold (gel.yaml)


def test_explanation_is_written_with_its_source() -> None:
    fixture = yaml.safe_load((ROOT / "tests" / "fixtures" / "expected_digests.yaml").read_text(encoding="utf-8"))["cases"]
    lam = next(c for c in fixture if c["name"] == "lambda_HindIII")
    assert "cI857ind1" in lam["not"] and NEB_MAP in lam["not_kaynagi"]
    gel = yaml.safe_load((ROOT / "data" / "gels" / "literature" / "dibartolomeis2011_fig3.yaml").read_text(encoding="utf-8"))
    assert "6557 + 125" in gel["lambda_suj_notu"]["aciklama"] and NEB_MAP in gel["lambda_suj_notu"]["kaynak"]
    entry = next(e for e in load_sequence_registry(REGISTRY) if e.accession == "NC_001416.1")
    assert entry.info_note.startswith("NC_001416.1 yabani tiptir.") and NEB_MAP in entry.info_source


def test_registered_reference_input_is_no_longer_offered_on_screen() -> None:
    """arayuz-sade: Module 01 offers only pasted text and FASTA upload, so the note of the registered λ reference is
    not shown there any more; the note itself stays in the registry (test above) and in the report fixtures."""
    at = open_module_01(str(ROOT / "app.py"), timeout=30)
    assert INPUT_REFERENCE not in at.radio(key="input_mode").options
    assert not any("cI857ind1 Sam7" in i.value for i in at.info)
