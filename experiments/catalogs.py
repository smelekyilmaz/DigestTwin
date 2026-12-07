"""Reproducible experiment enzyme catalogues from Bio.Restriction (Deney 4).

EXPERIMENT CATALOGUES, NOT THE PROJECT CATALOGUE (config/enzymes.yaml).

Selection rule:
1. Bio.Restriction.CommOnly (commercially available enzymes in the bundled REBASE data).
2. 6-base recognition site of A/C/G/T only (no ambiguity codes), palindromic.
3. Supported by DigestTwin's fragment model: one cut per site, known cut position
   (digesttwin.enzymes.resolve_enzyme accepts it).
4. One enzyme per recognition site (isoschizomers would be redundant): the
   alphabetically first name is kept.
5. random.Random(seed).sample of 40 from the sorted list; the 25 and 10
   catalogues are the first 25 / 10 of that sample (nested catalogues).

    python -m experiments.catalogs --seed 0
"""

from __future__ import annotations

import random
import re
from pathlib import Path

import yaml
from Bio import __version__ as biopython_version
from Bio.Restriction import CommOnly

from digesttwin.enzymes import resolve_enzyme
from digesttwin.exceptions import EnzymeError

CATALOG_DIR = Path(__file__).resolve().parent / "catalogs"
SIZES = (10, 25, 40)
RULE = ("Bio.Restriction.CommOnly; 6 bazlık, yalnızca A/C/G/T, palindromik tanıma dizisi; tek kesim/site ve bilinen "
        "kesim konumu (DigestTwin resolve_enzyme); tanıma dizisi başına bir enzim (alfabetik ilk); "
        "random.Random(seed).sample(40) — 25 ve 10'luk kataloglar bu örneğin ilk 25/10'u")
_ACGT = re.compile(r"^[ACGT]{6}$")


def eligible() -> list[str]:
    by_site: dict[str, str] = {}
    for enzyme in CommOnly:
        site = str(enzyme.site)
        if enzyme.size != 6 or not _ACGT.match(site) or not enzyme.is_palindromic():
            continue
        try:
            resolve_enzyme(str(enzyme))
        except EnzymeError:
            continue
        name = str(enzyme)
        if site not in by_site or name < by_site[site]:
            by_site[site] = name
    return sorted(by_site.values())


def build(seed: int = 0) -> dict[int, list[str]]:
    pool = eligible()
    if len(pool) < max(SIZES):
        raise RuntimeError(f"Kurala uyan enzim sayısı {len(pool)} < {max(SIZES)}.")
    sample = random.Random(seed).sample(pool, max(SIZES))
    return {n: sample[:n] for n in SIZES}


def write(seed: int = 0, folder: Path = CATALOG_DIR) -> list[Path]:
    folder.mkdir(parents=True, exist_ok=True)
    pool = eligible()
    paths = []
    for n, names in build(seed).items():
        data = {"not": "deney kataloğu, proje kataloğu değil", "kural": RULE, "seed": seed,
                "biopython": biopython_version, "uygun_enzim_sayisi": len(pool), "enzimler": names}
        path = folder / f"catalog_{n}.yaml"
        path.write_text(yaml.safe_dump(data, allow_unicode=True, sort_keys=False), encoding="utf-8")
        paths.append(path)
    return paths


def load(n: int, folder: Path = CATALOG_DIR) -> list[str]:
    data = yaml.safe_load((folder / f"catalog_{n}.yaml").read_text(encoding="utf-8"))
    return list(data["enzimler"])


if __name__ == "__main__":
    import argparse

    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--seed", type=int, default=0)
    for p in write(ap.parse_args().seed):
        print(p)
