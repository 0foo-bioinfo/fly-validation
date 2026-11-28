#!/usr/bin/env python3
"""How well do two CYP GFFs for the same genome agree?

Genes match by same-strand overlap. Lists the genes only one method found,
with names, which is where to look for a method's misses or false positives.

Source: none; it compares two of our routes with each other. Useful for
genomes with no truth set, where it is the only way to see what one route
finds that another does not.

How: a gene in A is shared if any gene in B overlaps it on the same strand,
and the other way round. Coordinates are used because the routes' IDs and
names differ.
INFO only: neither GFF is the truth, so there is nothing to pass or fail.
run_all.sh skips it because it takes two GFFs.

Usage: python3 cross_method.py A/STEM.gff B/STEM.gff
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent / "reference"))
import lib  # noqa: E402


def main(a, b):
    ga, gb = lib.genes(a), lib.genes(b)
    only_a = [g for g in ga if not any(lib.overlaps(g, h) for h in gb)]
    only_b = [g for g in gb if not any(lib.overlaps(g, h) for h in ga)]
    lab = lambda g: g["attrs"].get("gene_name") or g["attrs"].get("Name") or g["id"]
    return lib.report("cross_method", None,
                      [f"A {a}: {len(ga)} genes, {len(only_a)} not in B",
                       f"B {b}: {len(gb)} genes, {len(only_b)} not in A",
                       f"only A: {', '.join(map(lab, only_a[:40])) or '-'}",
                       f"only B: {', '.join(map(lab, only_b[:40])) or '-'}"])


if __name__ == "__main__":
    sys.exit(main(sys.argv[1], sys.argv[2]))
