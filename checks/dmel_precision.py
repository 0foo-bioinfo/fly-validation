#!/usr/bin/env python3
"""D. melanogaster: is every predicted gene a FlyBase P450?

The truth is the 87 genes of FlyBase gene group FBgg0001222
(truth/flybase_cyps.tsv). Four P450 loci that FlyBase leaves out of the group
because they are broken are not counted as false positives: they are listed
in KNOWN_BROKEN (and in truth/flybase_not_in_group.tsv). A method that finds
them is not wrong; they are just not functional P450s.

How:
1. A predicted gene that overlaps a FlyBase P450 (same strand) is fine.
2. Any other predicted gene is a false positive, unless its name, or the
   melanogaster gene it sits on, is one of the known broken loci.
3. For each false positive, name the melanogaster gene(s) it overlaps, so a
   reader can see what was mistaken for a P450.
PASS = no false positives. FAIL = any; they are listed with location.

Limits: only same-strand overlap is checked, so a model on the opposite
strand of a real P450 counts as a false positive. That is intended: it is a
different gene.

Usage: python3 dmel_precision.py DROSOPHILA_MELANOGASTER.gff
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import lib  # noqa: E402

# real P450 loci FlyBase excludes: pseudogenes Cyp6t2, Cyp6a15; Cyp9f3 (deletion
# removes the heme domain); Cyp6a16 (frameshift, a null allele in the reference
# strain per Good et al. 2014)
KNOWN_BROKEN = {"Cyp6t2", "Cyp6a15", "Cyp9f3", "Cyp6a16"}


def main(gff):
    reference = lib.dmel_reference()
    flybase = [g for g in reference if g["fbgn"]]
    false_pos, broken = [], []
    for p in lib.genes(gff):
        if any(lib.overlaps(p, cyp) for cyp in flybase):
            continue
        # the melanogaster genes this one sits on (skipping itself, if the
        # predicted gene was taken from the same annotation)
        under = [g["label"] for g in reference if g["id"] != p["id"] and lib.overlaps(p, g)]
        name = p["attrs"].get("Name") or p["id"]
        if name in KNOWN_BROKEN or KNOWN_BROKEN & set(under):
            broken.append(name)
        else:
            false_pos.append(f"{name} on {'/'.join(under) or 'no other gene'} ({p['seqid']}:{p['start']}-{p['end']})")
    return lib.report("dmel_precision", not false_pos,
                      [f"known broken P450 loci (not counted): {', '.join(broken) or '-'}",
                       f"false positives ({len(false_pos)}):", *false_pos])


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
