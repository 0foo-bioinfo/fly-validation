#!/usr/bin/env python3
"""D. melanogaster: are all 87 FlyBase P450s in the GFF?

The truth is FlyBase's gene group CYTOCHROME P450 (FBgg0001222,
reference/flybase_cyps.tsv). FlyBase builds the group from the InterPro P450
signature, following Dermauw et al. 2020.

How:
1. Get the 87 FlyBase P450s with coordinates from the melanogaster
   annotation (lib.dmel_reference).
2. A FlyBase P450 counts as found if any predicted gene overlaps it on the
   same strand. Coordinates are used because IDs and names differ between
   routes.
PASS = all 87 found. FAIL = any missed; they are listed.

Limits: overlap says the locus was found, not that the model is right; the
protein checks and dmel_one_to_one cover that. Example: on the proteome
route Cyp6a20 is missed, because its GFF CDS is 1,505 bp (not divisible by
3). A 1-bp frameshift near codon 80, most likely a reference-sequence error
that NCBI fixes in its protein (NP_611002.3), garbles the translation, and
GFF coordinates cannot express the fix.
The via-true-hog route has no melanogaster genes (melanogaster's GFF has no
hog= codes), so this check cannot score that route.

Usage: python3 dmel_recall.py DROSOPHILA_MELANOGASTER.gff
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent / "reference"))
import lib  # noqa: E402


def main(gff):
    predicted = lib.genes(gff)
    flybase = [g for g in lib.dmel_reference() if g["fbgn"]]
    missed = [cyp["cyp_name"] for cyp in flybase
              if not any(lib.overlaps(cyp, p) for p in predicted)]
    found = len(flybase) - len(missed)
    return lib.report("dmel_recall", not missed,
                      [f"{found}/{len(flybase)} FlyBase P450s found",
                       f"missed: {', '.join(sorted(missed)) or '-'}"], score=100 * found / len(flybase))


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
