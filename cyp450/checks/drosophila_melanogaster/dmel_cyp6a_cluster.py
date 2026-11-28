#!/usr/bin/env python3
"""D. melanogaster: is the Cyp6a cluster on 2R found whole and in order?

Good et al. 2014 / Dermauw et al. 2020: Cyp6a22, 6a17, 6a23, 6a19, 6a9, 6a20,
6a21, 6a8 then Cyp317a1 lie side by side. Tandem clusters are where methods
merge neighbours or lose copies, so this is the hardest local test for a
gene set.

How:
1. Look up each cluster gene's coordinates in the FlyBase reference.
2. Find the predicted genes overlapping it (same strand).
3. Take the first match's start for each, and check those starts run
   in one direction along the contig. Either direction is accepted: the
   papers' order is not tied to contig coordinates.
PASS = each cluster gene matched by exactly one predicted gene, and those
predicted genes in the same order along the contig. FAIL = a gene missing
(MISSING), matched twice (split, e.g. Cyp6a9 on the proteome route), or out
of order.

Limits: on the proteome route Cyp6a20 is missed because its CDS has a 1-bp
frameshift the GFF cannot fix (see dmel_recall), so this check fails there
for a reason outside the method.

Usage: python3 dmel_cyp6a_cluster.py DROSOPHILA_MELANOGASTER.gff
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent / "reference"))
import lib  # noqa: E402

CLUSTER = ["Cyp6a22", "Cyp6a17", "Cyp6a23", "Cyp6a19", "Cyp6a9", "Cyp6a20", "Cyp6a21", "Cyp6a8", "Cyp317a1"]


def main(gff):
    predicted = lib.genes(gff)
    flybase = {g["cyp_name"]: g for g in lib.dmel_reference() if g["fbgn"]}
    lines, ok, order, once = [], True, [], 0
    for name in CLUSTER:
        over = [p for p in predicted if lib.overlaps(flybase[name], p)]
        lines.append(f"{name:<9} {flybase[name]['start']:>10,}  predicted: {', '.join(p['id'] for p in over) or 'MISSING'}")
        ok = ok and len(over) == 1
        once += len(over) == 1
        order += [p["start"] for p in over[:1]]
    in_order = order == sorted(order) or order == sorted(order, reverse=True)
    lines.append(f"in order along the contig: {in_order}")
    # score: cluster genes matched exactly once (the order is pass/fail only)
    return lib.report("dmel_cyp6a_cluster", ok and in_order, lines, score=100 * once / len(CLUSTER))


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
