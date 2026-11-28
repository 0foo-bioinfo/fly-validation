#!/usr/bin/env python3
"""Are Cyp18a1 and Cyp306a1 (phantom) neighbours on opposite strands?

The two arose by duplication and have stayed side by side on opposite strands
for over 600 Myr (Dermauw et al. 2020, p.12). Finding the pair tests that both
genes were found and named right, and that the assembly keeps them together.

Source: Dermauw p.12 calls them "head to head in the honey bee and
Drosophila". But the melanogaster annotation shows them tail to tail, 3'
ends 105 bp apart. So the check requires opposite strands and adjacency,
and only reports the orientation. MAX_GAP is our choice: generous, since
only adjacency matters.

How:
1. Take each gene's longest protein (one per gene, most likely complete),
   and only if it is at least MIN_AA (300) aa: shorter ones are fragments
   that would count as extra copies (audit 2026-11-28).
2. Name each predicted gene after its best phmmer hit (E <= 1e-10) among the
   87 melanogaster P450s (reference/dmel_cyp_proteins.faa).
3. Find the one Cyp18a1 and the one Cyp306a1, then compare contig, strands
   and the gap between them.
PASS = one of each, same contig, opposite strands, within MAX_GAP bp.
FAIL = otherwise, including zero or two copies of either.

Limits: naming by nearest melanogaster relative works within drosophilids.
A pair split across two contigs fails even if both genes are fine; that is
an assembly problem, not a gene-set one.

Usage: python3 cyp18a1_cyp306a1_neighbours.py STEM.gff
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent.parent / "reference"))
import lib  # noqa: E402

MAX_GAP = 50000
MIN_AA = 300


def main(gff):
    genes = {g["id"]: g for g in lib.genes(gff)}
    # fragments (< MIN_AA) would be named after a gene and count as an extra copy
    proteins = {g: s for g, (_, s) in lib.longest_per_gene(lib.proteins(gff)).items() if len(s) >= MIN_AA}
    best = lib.phmmer_best_hits(proteins, lib.REFERENCE / "dmel_cyp_proteins.faa")
    a = [genes[g] for g, (t, _) in best.items() if t == "Cyp18a1"]
    b = [genes[g] for g, (t, _) in best.items() if t == "Cyp306a1"]
    if len(a) != 1 or len(b) != 1:
        return lib.report("cyp18a1_cyp306a1_neighbours", False, [f"Cyp18a1 x{len(a)}, Cyp306a1 x{len(b)}: need one each"])
    a, b = a[0], b[0]
    left, right = sorted((a, b), key=lambda g: g["start"])
    opposite = left["strand"] != right["strand"]
    # which ends face each other: a '+' gene's 3' end is on its right, a '-' gene's 5' end is
    orientation = {("+", "-"): "tail to tail", ("-", "+"): "head to head"}.get(
        (left["strand"], right["strand"]), "same strand")
    # negative if the two genes overlap
    gap = right["start"] - left["end"]
    ok = a["seqid"] == b["seqid"] and opposite and gap <= MAX_GAP
    return lib.report("cyp18a1_cyp306a1_neighbours", ok,
                      [f"Cyp18a1 {a['id']} {a['seqid']}:{a['start']}-{a['end']}{a['strand']}",
                       f"Cyp306a1 {b['id']} {b['seqid']}:{b['start']}-{b['end']}{b['strand']}",
                       f"same contig {a['seqid'] == b['seqid']}, {orientation}, gap {gap:,} bp"])


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
