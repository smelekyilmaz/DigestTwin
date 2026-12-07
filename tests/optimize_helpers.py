"""Shared synthetic data for optimisation tests (label: sentetik)."""

from __future__ import annotations

import random
from pathlib import Path

from digesttwin.enzymes import load_catalog

TEST_CATALOG_PATH = Path(__file__).resolve().parent / "fixtures" / "test_catalog.yaml"
TEST_CATALOG = tuple(load_catalog(TEST_CATALOG_PATH).names)  # 10 enzymes, test only


def build_seq(length: int, sites: dict[int, str]) -> str:
    """Poly-A of ``length`` with recognition ``sites`` written at 1-based start positions.

    Poly-A contains no site of the test-catalogue enzymes, so the only cuts are
    the inserted ones (checked in the tests).
    """
    bases = ["A"] * length
    for start, site in sites.items():
        bases[start - 1:start - 1 + len(site)] = list(site)
    return "".join(bases)


def random_dna(length: int = 5000, seed: int = 7) -> str:
    """Seeded synthetic random DNA (label: sentetik)."""
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(length))
