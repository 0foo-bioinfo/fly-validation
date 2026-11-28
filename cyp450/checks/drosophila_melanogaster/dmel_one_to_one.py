#!/usr/bin/env python3
"""D. melanogaster: is each FlyBase P450 exactly one predicted gene?

Recall and precision can both be perfect while the gene count is still
wrong. This check catches the two ways that happens:
split  = one FlyBase P450 covered by two or more predicted genes (the locus is
         counted twice, e.g. a RefSeq model plus an AUGUSTUS one).
merged = one predicted gene covering two or more FlyBase P450s (neighbours
         fused, a risk in the tandem clusters like Cyp6a and Cyp313a).

Source: the truth is the 87 FlyBase P450s (reference/flybase_cyps.tsv).
Example of a split seen on the proteome route: Cyp6a9, because the _final
GFFs merge RefSeq with AUGUSTUS models and gene-G00000008877 sits on it.

How: for each FlyBase P450, list the predicted genes overlapping it (same
strand); for each predicted gene, list the FlyBase P450s it overlaps. More
than one either way is reported.
PASS = no splits and no merges. FAIL = any; they are listed.

Usage: python3 dmel_one_to_one.py DROSOPHILA_MELANOGASTER.gff
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent / "reference"))
import lib  # noqa: E402


def main(gff):
    predicted = lib.genes(gff)
    flybase = [g for g in lib.dmel_reference() if g["fbgn"]]
    split, merged, bad = [], [], set()
    for cyp in flybase:
        over = [p["id"] for p in predicted if lib.overlaps(cyp, p)]
        if len(over) > 1:
            bad.add(cyp["cyp_name"])
            split.append(f"{cyp['cyp_name']} <- {', '.join(over)}")
    for p in predicted:
        over = [cyp["cyp_name"] for cyp in flybase if lib.overlaps(cyp, p)]
        if len(over) > 1:
            bad.update(over)
            merged.append(f"{p['id']} -> {', '.join(over)}")
    return lib.report("dmel_one_to_one", not split and not merged,
                      [f"split ({len(split)}):", *split, f"merged ({len(merged)}):", *merged],
                      score=100 * (len(flybase) - len(bad)) / len(flybase))


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
