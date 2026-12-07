"""Digest cases D1–D8 (core) and edge cases E1–E6.

Inputs, hand-calculated expectations and the step-by-step calculation of every
case live in tests/fixtures/digest_cases.yaml ("calculation" field), so that
this test and scripts/export_cases.py (results/tab1_cases.csv) share one source.
"""

from __future__ import annotations

from pathlib import Path

import pytest
import yaml

from digesttwin.digest import digest, fragments
from digesttwin.exceptions import SequenceError
from digesttwin.models import LABEL_USER
from digesttwin.sequence_io import parse_input
from tests.conftest import assert_digest_invariants

CASES = yaml.safe_load((Path(__file__).parent / "fixtures" / "digest_cases.yaml").read_text(encoding="utf-8"))["cases"]


def test_case_file_has_all_eight_core_cases() -> None:
    core = {c["id"][:2] for c in CASES if c["core"]}
    assert core == {f"D{i}" for i in range(1, 9)}


@pytest.mark.parametrize("case", [c for c in CASES if "expected" in c], ids=lambda c: c["id"])
def test_digest_case(case: dict) -> None:
    record = parse_input(case["input"])
    result = digest(record.sequence, case["enzymes"], circular=case["circular"])
    expected = case["expected"]
    hint = f"{case['id']} — hesap: {case['calculation']}"

    got_sites = [{"position": s.position, "enzymes": list(s.enzymes)} for s in result.cut_sites]
    assert got_sites == expected["cut_sites"], hint
    assert result.fragment_lengths == expected["fragments"], hint
    if "warning" in expected:
        assert any(expected["warning"] in w for w in result.warnings), hint
    assert_digest_invariants(result)


@pytest.mark.parametrize("case", [c for c in CASES if "expected_error" in c], ids=lambda c: c["id"])
def test_invalid_input_case(case: dict) -> None:
    with pytest.raises(SequenceError) as info:
        parse_input(case["input"])
    assert case["expected_error"] in str(info.value), case["calculation"]


def test_lowercase_whitespace_input_is_normalised() -> None:
    record = parse_input(">ornek dizi\naaaa gaat\ntc aaaa\n")
    assert record.sequence == "AAAAGAATTCAAAA"
    assert record.name == "ornek"
    assert record.source_label == LABEL_USER


def test_repeated_enzyme_counted_once() -> None:
    result = digest("AAAAGAATTCAAAA", ["EcoRI", "EcoRI", "EcoRI"], circular=False)
    assert result.enzymes == ("EcoRI",)
    assert len(result.cut_sites) == 1
    assert_digest_invariants(result)


def test_wrapping_fragment_coordinates() -> None:
    # D6: BamHI cut after 7, EcoRI cut after 18 on 19 bp circle.
    result = digest("ATTCAAGGATCCAAAAAGA", ["EcoRI", "BamHI"], circular=True)
    first, second = result.fragments
    assert (first.start, first.end, first.length, first.wraps_origin) == (8, 18, 11, False)
    assert (second.start, second.end, second.length, second.wraps_origin) == (19, 7, 8, True)


@pytest.mark.parametrize(
    ("length", "positions", "circular", "expected"),
    [
        (10, [], False, [10]),
        (10, [0, 10], False, [10]),  # cuts at linear ends are ignored -> no 0 bp fragment
        (10, [5, 5], False, [5, 5]),  # duplicate position counted once
        (10, [], True, []),
        (10, [10], True, [10]),  # origin junction
        (10, [0], True, [10]),  # origin junction given as 0
        (10, [3, 7], True, [4, 6]),
        (12, [1, 11], False, [1, 10, 1]),
    ],
)
def test_fragments_function_never_returns_zero_bp(length: int, positions: list[int], circular: bool, expected: list[int]) -> None:
    lengths = [f.length for f in fragments(length, positions, circular)]
    assert lengths == expected
    assert all(x > 0 for x in lengths)
    if lengths:
        assert sum(lengths) == length
