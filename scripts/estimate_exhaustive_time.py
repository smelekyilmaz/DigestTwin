"""Estimate the run time of exhaustive search for a 40-enzyme / <=5 space (760 098 combinations).

Measures the first N combinations (default 10 000) in the exact order used by
exhaustive_search() and extrapolates linearly. Also times the 10 / <=3 space
(175) for comparison.

Catalogue: 40 commercially available, unambiguous 6-bp-site enzymes that cut
once per site, taken from Bio.Restriction (CommOnly) in alphabetical order.
TEST/EXPERIMENT SELECTION ONLY, not the project catalogue.
DNA: seeded synthetic random sequence (label: sentetik).

Run: .venv\\Scripts\\python.exe scripts\\estimate_exhaustive_time.py [--length 10000] [--n 10000]
"""

from __future__ import annotations

import argparse
import itertools
import platform
import random
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from Bio.Restriction import CommOnly  # noqa: E402

from digesttwin.optimize.baselines import iter_combinations, space_size  # noqa: E402
from digesttwin.optimize.fitness import CutIndex, Evaluator, FitnessConfig  # noqa: E402


def catalog_40() -> list[str]:
    names = sorted(
        str(e) for e in CommOnly
        if len(e.site) == 6 and not e.is_ambiguous() and not e.cut_twice() and not e.is_unknown()
        and set(e.site) <= set("ACGT")
    )
    return names[:40]


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--length", type=int, default=10_000, help="synthetic DNA length (bp)")
    parser.add_argument("--n", type=int, default=10_000, help="combinations to measure")
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--full", action="store_true", help="also run the full exhaustive search once")
    args = parser.parse_args()

    rng = random.Random(args.seed)
    seq = "".join(rng.choice("ACGT") for _ in range(args.length))
    catalog = catalog_40()
    cfg = FitnessConfig(max_enzymes=5)

    t0 = time.perf_counter()
    index = CutIndex(seq, False, catalog)
    t_index = time.perf_counter() - t0
    ev = Evaluator(index, cfg)
    total = space_size(len(catalog), 5)

    t0 = time.perf_counter()
    for combo in itertools.islice(iter_combinations(len(catalog), 5), args.n):
        ev.evaluate_combo(combo, store=False)
    t_sample = time.perf_counter() - t0
    per_combo = t_sample / args.n
    # The first combinations are small (1-2 enzymes); measure a 5-enzyme block too.
    five = list(itertools.islice(itertools.combinations(range(40), 5), args.n))
    t0 = time.perf_counter()
    for combo in five:
        ev.evaluate_combo(combo, store=False)
    per_combo_5 = (time.perf_counter() - t0) / len(five)
    n5 = total - space_size(40, 4)  # combinations with exactly 5 enzymes
    estimate = space_size(40, 4) * per_combo + n5 * per_combo_5

    small = Evaluator(CutIndex(seq, False, catalog[:10]), FitnessConfig())
    t0 = time.perf_counter()
    for combo in iter_combinations(10, 3):
        small.evaluate_combo(combo, store=False)
    t_small = time.perf_counter() - t0

    print(f"Makine: {platform.processor() or platform.machine()} | Python {platform.python_version()}")
    print(f"DNA: sentetik rastgele {args.length} bp (seed {args.seed}); katalog: 40 enzim (Bio.Restriction CommOnly, test seçimi)")
    print(f"Kesim indeksi (40 enzim, bir kez): {t_index:.3f} s")
    print(f"İlk {args.n} kombinasyon (sıra: 40 tekli, 780 ikili, kalanı 3 enzimli): {t_sample:.3f} s -> {per_combo * 1e6:.1f} µs/kombinasyon")
    print(f"{len(five)} adet 5 enzimli kombinasyon: {per_combo_5 * 1e6:.1f} µs/kombinasyon")
    print(f"Uzay 40/<=5 = {total:,} ( <=4: {space_size(40, 4):,}; tam 5: {n5:,} )".replace(",", "."))
    print(f"Tahmini tam arama süresi: {estimate:.1f} s (~{estimate / 60:.1f} dk) + kesim indeksi")
    print(f"Karşılaştırma 10/<=3 = 175 kombinasyon: {t_small * 1000:.1f} ms")
    if args.full:
        from digesttwin.optimize.baselines import exhaustive_search

        res = exhaustive_search(Evaluator(index, cfg), 5, limit=None)
        count = f"{res.unique_evaluations:,}".replace(",", ".")
        print(f"GERÇEK tam arama: {count} kombinasyon, {res.seconds:.1f} s; "
              f"optimum {' + '.join(res.best.combo)} = {res.best.total:.4f}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
