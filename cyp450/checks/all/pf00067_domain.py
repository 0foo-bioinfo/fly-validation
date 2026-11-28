#!/usr/bin/env python3
"""Does every predicted CYP gene carry the P450 domain (Pfam PF00067)?

Source: Pfam's PF00067 model and its own gathering threshold (--cut_ga), so
no threshold is ours.

How:
1. Take each gene's longest protein (one per gene, most likely complete).
2. Search them with hmmsearch --cut_ga against PF00067.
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
    best = lib.longest_per_gene(lib.proteins(gff))
    hits = lib.hmmer_domains({g: s for g, (_, s) in best.items()}, hmm)
    genes = [g["id"] for g in lib.genes(gff)]
    no_protein = [g for g in genes if g not in best]
    miss = [g for g in genes if g in best and g not in hits]
    return lib.report("pf00067_domain", not miss and not no_protein,
                      [f"{len(genes) - len(miss) - len(no_protein)}/{len(genes)} genes hit PF00067",
                       f"no hit ({len(miss)}): {', '.join(miss[:30]) or '-'}{' ...' if len(miss) > 30 else ''}",
                       f"no protein ({len(no_protein)}): {', '.join(no_protein[:30]) or '-'}"])


if __name__ == "__main__":
    # argv[2] is the literal "--hmm"; its value, argv[3], is passed as hmm
    sys.exit(main(*sys.argv[1:2], *sys.argv[3:4]))
