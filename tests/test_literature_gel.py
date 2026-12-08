"""Literature gel (DiBartolomeis 2011 Fig. 3, TEST data): metadata file loads and its expected bands equal Module 01.

No threshold on results is tested here (test data must not steer the algorithm)."""

from __future__ import annotations

from pathlib import Path

import pytest
import yaml

from digesttwin.digest import digest
from digesttwin.sequence_io import load_fasta

ROOT = Path(__file__).resolve().parents[1]
META = ROOT / "data" / "gels" / "literature" / "dibartolomeis2011_fig3.yaml"
LAMBDA = ROOT / "data" / "sequences" / "lambda_NC_001416.1.fasta"


def _meta() -> dict:
    if not META.exists():
        pytest.skip("Literatür jeli YAML dosyası yok (data/gels/literature/).")
    return yaml.safe_load(META.read_text(encoding="utf-8"))


def test_literature_gel_yaml_loads_with_source_and_license() -> None:
    meta = _meta()
    assert meta["kaynak"]["doi"] == "10.1187/cbe.10-07-0098" and meta["kaynak"]["pmcid"] == "PMC3046893"
    assert "CC BY-NC-SA 3.0" in meta["kaynak"]["lisans"]
    assert "TEST" in meta["veri_etiketi"] and "lane_assignment" in meta
    assert "KULLANILMAZ" in meta["figur_aciklamasi"]["merdivenler"]["M1"] and "M1" not in meta["beklenen_bantlar"]


@pytest.mark.parametrize("marker", ["M2", "M3"])
def test_literature_gel_expected_bands_equal_module01(marker: str) -> None:
    info = _meta()["beklenen_bantlar"][marker]
    assert info["topoloji"] == "doğrusal" and "digesttwin 01 + NC_001416.1" in info["kaynak"]
    d = digest(load_fasta(LAMBDA).sequence, info["enzimler"], False)
    assert info["parcalar_bp"] == sorted(d.fragment_lengths, reverse=True)
