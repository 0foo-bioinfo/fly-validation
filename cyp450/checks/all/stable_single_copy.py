#!/usr/bin/env python3
"""Do the 30 'stable' P450s each occur exactly once?

Good et al. 2014 (Table 1) found 30 P450s with exactly one copy in all 12
Drosophila species. They are the best yardstick for missed and duplicated
genes, because the right answer for each is 1.

How:
1. Take each gene's longest protein (one per gene, most likely complete).
2. Name each predicted gene after its best phmmer hit (E <= 1e-10) among the
   87 melanogaster P450s (reference/dmel_cyp_proteins.faa).
3. Each stable gene should then be the best hit of exactly one predicted gene.
0 = missed (or lost); 2+ = split model, duplicate model, or a real duplication.
PASS = all 30 exactly once. FAIL = any missing or more than once.

Limits: stability fades with distance (Dermauw et al. 2020: half-life ~50
Myr), so expect a few misses outside the genus Drosophila. Naming by nearest
melanogaster relative also gets less sure with distance.

Usage: python3 stable_single_copy.py STEM.gff
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent / "reference"))
import lib  # noqa: E402
from collections import Counter  # noqa: E402

# Good et al. 2014, Table 1
STABLE = ["Cyp18a1", "Cyp314a1", "Cyp4g1", "Cyp6v1", "Cyp303a1", "Cyp4ad1", "Cyp301a1", "Cyp305a1",
          "Cyp4g15", "Cyp313b1", "Cyp4aa1", "Cyp302a1", "Cyp49a1", "Cyp317a1", "Cyp309a2", "Cyp6g2",
          "Cyp6a22", "Cyp9c1", "Cyp6u1", "Cyp4d14", "Cyp309a1", "Cyp318a1", "Cyp28c1", "Cyp312a1",
          "Cyp315a1", "Cyp311a1", "Cyp4ae1", "Cyp316a1", "Cyp306a1", "Cyp4s3"]


def main(gff):
    proteins = {g: s for g, (_, s) in lib.longest_per_gene(lib.proteins(gff)).items()}
    best = lib.phmmer_best_hits(proteins, lib.REFERENCE / "dmel_cyp_proteins.faa")
    copies = Counter(target for target, _ in best.values())
    missing = [g for g in STABLE if copies[g] == 0]
    extra = [f"{g} x{copies[g]}" for g in STABLE if copies[g] > 1]
    return lib.report("stable_single_copy", not missing and not extra,
                      [f"{sum(copies[g] == 1 for g in STABLE)}/30 stable P450s found exactly once",
                       f"missing: {', '.join(missing) or '-'}", f"more than once: {', '.join(extra) or '-'}"])


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
