#!/usr/bin/env python3
"""Do the CYP genes fall into the four insect P450 clans in plausible numbers?

Insects have four P450 clans (Dermauw et al. 2020): CYP2, CYP3, CYP4 and
mitochondrial. Melanogaster has 7 / 36 / 32 / 12 (FlyBase clan groups, in
reference/flybase_cyps.tsv). The ranges are our choice around the melanogaster
numbers; the CYP3 top (58) is the 95th percentile over the 301 genomes
(audit 2026-11-28; it was 50). CYP3 and CYP4 hold the families that expand and contract (Cyp6,
Cyp4p, Cyp313a ...), so their ranges are wide; CYP2 and mito are mostly
conserved single-copy genes, so theirs are narrow.

How:
1. Take each gene's longest protein (one per gene, most likely complete).
2. phmmer it against the 87 melanogaster P450s (reference/dmel_cyp_proteins.faa).
   The best hit at E <= 1e-10 is its nearest melanogaster relative, and that
   relative's clan becomes the gene's clan.
3. Count genes per clan and compare with the ranges.
PASS = every gene has a hit and every clan is within its range.
FAIL = a clan out of range, or any gene with no hit. A gene with no hit to
any melanogaster P450 is suspect: either not a P450 or badly modelled.

Limits: a nearest-relative assignment works within drosophilids. Genes with
no melanogaster ortholog (Good et al. 2014 name 5 such clades in the
Drosophila subgenus, e.g. Dvir\\GJ21709) get their closest relative's clan,
or no hit. So outside Drosophila a no-hit can be a real P450.

Usage: python3 clan_proportions.py STEM.gff
"""
import sys
from collections import Counter
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent.parent / "reference"))
import lib  # noqa: E402

# clan: (melanogaster, low, high)
CLANS = {"CYP2": (7, 6, 10), "CYP3": (36, 25, 58), "CYP4": (32, 22, 40), "mito": (12, 9, 14)}


def main(gff):
    # reference header: ">Cyp6a8 clan=CYP3 fbgn=..." -> {"Cyp6a8": "CYP3"}
    clan_of = {name: hdr.split("clan=")[1].split()[0]
               for name, hdr, _ in lib.read_fasta(lib.REFERENCE / "dmel_cyp_proteins.faa")}
    proteins = {g: s for g, (_, s) in lib.longest_per_gene(lib.proteins(gff)).items()}
    best = lib.phmmer_best_hits(proteins, lib.REFERENCE / "dmel_cyp_proteins.faa")
    count = Counter(clan_of[target] for target, _ in best.values())
    lines, ok = [], True
    for clan, (dmel, low, high) in CLANS.items():
        inside = low <= count[clan] <= high
        ok = ok and inside
        lines.append(f"{clan:<5} {count[clan]:>3}   expected {low}-{high} (melanogaster {dmel})"
                     f"{'' if inside else '   <-- out of range'}")
    no_hit = [g for g in proteins if g not in best]
    ok = ok and not no_hit
    lines.append(f"no melanogaster P450 hit ({len(no_hit)}): {', '.join(no_hit[:30]) or '-'}")
    return lib.report("clan_proportions", ok, lines)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
