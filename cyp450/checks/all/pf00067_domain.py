#!/usr/bin/env python3
"""Does every predicted CYP gene carry the P450 domain (Pfam PF00067)?

Source: Pfam's PF00067 model and its own gathering threshold (--cut_ga), so
no threshold is ours.

How:
1. Take every isoform's protein.
2. Search them with hmmsearch --cut_ga against PF00067. A gene hits if any
   one isoform does, as in internal_stop: one P450 isoform makes it a P450
   gene. (Testing only the longest isoform failed genes whose longest
   isoform is a read-through or chimeric model, e.g. Scaptomyza pallida
   gene-G00000003832: 1,006-aa isoform with no domain, 604-aa isoform a full P450.)
3. List genes with no hit, and genes with no protein at all in the proteome
   (an mRNA ID that gffread did not translate).
This is independent of how the method chose the gene, so it tests
annotation- and HOG-based sets directly; for the proteome route it is true
by construction, since that route picks genes by this same domain.
PASS = every gene hits. FAIL = any gene with no hit or no protein.

Limits: a fragment can still pass if enough of the domain is there;
protein_length catches those.

Usage: python3 pf00067_domain.py STEM.gff [--hmm /fly-data/shared/PF00067.hmm]
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent / "reference"))
import lib  # noqa: E402


def main(gff, hmm="/fly-data/shared/PF00067.hmm"):
    prots = lib.proteins(gff)
    hits = lib.hmmer_domains({m: s for m, (_, s) in prots.items()}, hmm)
    hit_genes = {gid for m, (gid, _) in prots.items() if m in hits}
    with_protein = {gid for gid, _ in prots.values()}
    genes = [g["id"] for g in lib.genes(gff)]
    no_protein = [g for g in genes if g not in with_protein]
    miss = [g for g in genes if g in with_protein and g not in hit_genes]
    return lib.report("pf00067_domain", not miss and not no_protein,
                      [f"{len(genes) - len(miss) - len(no_protein)}/{len(genes)} genes hit PF00067",
                       f"no hit ({len(miss)}): {', '.join(miss[:30]) or '-'}{' ...' if len(miss) > 30 else ''}",
                       f"no protein ({len(no_protein)}): {', '.join(no_protein[:30]) or '-'}"],
                      score=100 * (len(genes) - len(miss) - len(no_protein)) / len(genes))


if __name__ == "__main__":
    # argv[2] is the literal "--hmm"; its value, argv[3], is passed as hmm
    sys.exit(main(*sys.argv[1:2], *sys.argv[3:4]))
