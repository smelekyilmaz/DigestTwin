"""Reference digests from tests/fixtures/expected_digests.yaml (sourced values).

Every field must be filled from a cited source by the team. While any value is a
TODO placeholder the case is SKIPPED with the reason; a skipped case is not
"verified". FASTA files are expected under data/sequences/.
"""

from __future__ import annotations

from pathlib import Path

import pytest
import yaml

from digesttwin.digest import digest
from digesttwin.models import LABEL_REFERENCE
from digesttwin.sequence_io import load_fasta
from tests.conftest import assert_digest_invariants

ROOT = Path(__file__).resolve().parents[1]
FIELDS = ("sequence_file", "enzymes", "circular", "expected_fragments", "source")
CASES = yaml.safe_load((ROOT / "tests" / "fixtures" / "expected_digests.yaml").read_text(encoding="utf-8"))["cases"]


def _todo_fields(case: dict) -> list[str]:
    return [f for f in FIELDS if isinstance(case.get(f), str) and case[f].strip().upper().startswith("TODO")]


@pytest.mark.parametrize("case", CASES, ids=lambda c: str(c.get("name", c.get("sequence_file"))))
def test_reference_digest(case: dict) -> None:
    todo = _todo_fields(case)
    if todo:
        pytest.skip(f"Referans değerler henüz kaynaktan girilmedi (TODO alanlar: {', '.join(todo)}).")
    path = ROOT / "data" / "sequences" / case["sequence_file"]
    if not path.is_file():
        pytest.skip(f"FASTA dosyası yok: data/sequences/{case['sequence_file']} (README'deki NCBI adımlarına bakın).")
    record = load_fasta(path, source_label=LABEL_REFERENCE)
    result = digest(record.sequence, case["enzymes"], circular=bool(case["circular"]))
    assert sorted(result.fragment_lengths) == sorted(case["expected_fragments"]), case["source"]
    assert_digest_invariants(result)
