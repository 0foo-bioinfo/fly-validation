#!/usr/bin/env python3
"""Are the Halloween genes there, the P450s every insect needs to make ecdysone?

phantom (Cyp306a1), disembodied (Cyp302a1), shadow (Cyp315a1) and shade
(Cyp314a1) are single copy in every Drosophila (Good et al. 2014, Table 1).
spook/spookier (Cyp307a1/a2) are paralogs from duplications: 1-2 copies. A
fly cannot live without these, so a missing one is a missed gene or a broken
assembly.

How:
1. Take each gene's longest protein (one per gene, most likely complete),
   and only if it is at least MIN_AA (300) aa: shorter ones are fragments
   that would count as extra copies (audit 2026-11-28).
2. Name each predicted gene after its best phmmer hit (E <= 1e-10) among the
   87 melanogaster P450s (reference/dmel_cyp_proteins.faa).
3. Count how many predicted genes carry each Halloween name, and report the
   counts. Cyp307a1 (spook) and Cyp307a2 (spookier) are listed apart and as a
   total: the paralogs' copy number varies between species.
INFO only, no PASS/FAIL: the copy numbers are the result. Expected, from
Good 2014: 1 each of the four single-copy genes and 1-2 Cyp307a in total. 0
is a miss (or a broken assembly), 2+ a split or duplicate model.
run_every_species.py gathers the counts into cyp450_halloween_counts.tsv and
cyp450_halloween_summary.tsv.

Limits: naming by nearest melanogaster relative works within drosophilids.
A truncated or fused model can take a neighbour's name and miscount.

Usage: python3 halloween_genes.py STEM.gff
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent.parent / "reference"))
import lib  # noqa: E402
from collections import Counter  # noqa: E402

SINGLE = {"Cyp306a1": "phantom", "Cyp302a1": "disembodied", "Cyp315a1": "shadow", "Cyp314a1": "shade"}
MIN_AA = 300


def main(gff):
    # fragments (< MIN_AA) would be named after a gene and count as an extra copy
    proteins = {g: s for g, (_, s) in lib.longest_per_gene(lib.proteins(gff)).items() if len(s) >= MIN_AA}
    best = lib.phmmer_best_hits(proteins, lib.REFERENCE / "dmel_cyp_proteins.faa")
    copies = Counter(target for target, _ in best.values())
    spook = copies["Cyp307a1"] + copies["Cyp307a2"]
    head = ", ".join(f"{name} {copies[g]}" for g, name in SINGLE.items()) + f", spook(ier) {spook}"
    lines = [head]
    lines += [f"{name:<12} {g}: {copies[g]}" for g, name in SINGLE.items()]
    lines += [f"{'spook':<12} Cyp307a1: {copies['Cyp307a1']}",
              f"{'spookier':<12} Cyp307a2: {copies['Cyp307a2']}",
              f"{'spook(ier)':<12} Cyp307a: {spook}  (total)",
              "expected: 1 each of the four single-copy genes, 1-2 Cyp307a in total"]
    return lib.report("halloween_genes", None, lines)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
