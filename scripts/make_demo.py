"""Generate the exhibition demo DNA (SYNTHETIC) into data/demo/.

A seeded random A/C/G/T sequence of 2 000 bp. Every accidental XbaI (TCTAGA)
or SmaI (CCCGGG) site is removed, then the sites are written at known
positions (1-based start of the recognition site):

    XbaI  T^CTAGA  at 250 and 1400  -> cuts after base 250 and 1400
    SmaI  CCC^GGG  at 700           -> cut after base 702

Expected fragments (linear; hand-computable from the cut rule in docs/ARCHITECTURE.md):
    XbaI         250 / 1150 / 600
    SmaI         702 / 1298
    XbaI + SmaI  250 / 452 / 698 / 600

    python scripts/make_demo.py --seed 0
"""

from __future__ import annotations

import argparse
import random
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]
DEMO_DIR = ROOT / "data" / "demo"
LENGTH = 2000
SITES = {"XbaI": ("TCTAGA", (250, 1400)), "SmaI": ("CCCGGG", (700,))}


def build(seed: int) -> str:
    rng = random.Random(seed)
    bases = [rng.choice("ACGT") for _ in range(LENGTH)]
    reserved = {p - 1 + k for _, starts in SITES.values() for p in starts for k in range(6)}
    patterns = [site for site, _ in SITES.values()]
    changed = True
    while changed:  # break accidental sites by changing one free base
        changed = False
        text = "".join(bases)
        for pat in patterns:
            i = text.find(pat)
            while i != -1:
                free = [j for j in range(i, i + 6) if j not in reserved]
                if free:
                    j = free[len(free) // 2]
                    bases[j] = "A" if bases[j] != "A" else "T"
                    changed = True
                i = text.find(pat, i + 1)
        for site, starts in SITES.values():
            for p in starts:
                bases[p - 1:p + 5] = list(site)
    return "".join(bases)


def write(seed: int, folder: Path = DEMO_DIR) -> Path:
    seq = build(seed)
    folder.mkdir(parents=True, exist_ok=True)
    fasta = folder / "ornek_dna_2000bp.fasta"
    lines = [seq[i:i + 70] for i in range(0, len(seq), 70)]
    fasta.write_text(">ornek_dna_2000bp sentetik demo dizisi (seed %d)\n%s\n" % (seed, "\n".join(lines)), encoding="utf-8")
    meta = {
        "etiket": "sentetik",
        "not": "Sergi demosu için üretilmiş SENTETİK dizi; gerçek bir organizma veya plazmid değildir.",
        "dosya": fasta.name,
        "uretici": "scripts/make_demo.py",
        "seed": seed,
        "uzunluk": LENGTH,
        "topoloji": "dogrusal",
        "enzimler": list(SITES),
        "siteler": {name: {"tanima": site, "baslangic_1_tabanli": list(starts)} for name, (site, starts) in SITES.items()},
        "beklenen_parcalar_dogrusal": {"XbaI": [250, 1150, 600], "SmaI": [702, 1298], "XbaI+SmaI": [250, 452, 698, 600]},
    }
    (folder / "demo.yaml").write_text(yaml.safe_dump(meta, allow_unicode=True, sort_keys=False), encoding="utf-8")
    return fasta


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--seed", type=int, default=0)
    print(write(ap.parse_args().seed))
