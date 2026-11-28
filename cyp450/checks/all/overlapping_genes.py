#!/usr/bin/env python3
"""Do any two predicted CYP genes share coding sequence on the same strand?

Two gene models whose CDS overlap on one strand are the same locus annotated
twice (two pipelines, or a split model), which double-counts a CYP. Genes whose
spans overlap but whose CDS do not (one nested in the other's intron, or only
UTRs touching) are different genes and are not counted.

Source: our choice. It exists for every genome because the _final GFFs merge
RefSeq with AUGUSTUS models; in melanogaster this made Cyp6a9 count twice
(gene-G00000008877 sits on it). dmel_one_to_one sees that only in
melanogaster; this check sees it anywhere.

How: every pair of genes on the same contig and strand whose spans overlap;
the pair counts if any CDS piece of one overlaps any CDS piece of the other.
Opposite-strand overlaps are left alone: they are different genes.
PASS = none. FAIL = any pair sharing CDS; they are listed with the shared region.
(Audit 2026-11-28: 182 of 666 span-overlap pairs shared no CDS.)

Usage: python3 overlapping_genes.py STEM.gff
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent / "reference"))
import lib  # noqa: E402


def main(gff):
    gs = sorted(lib.genes(gff), key=lambda g: (g["seqid"], g["strand"], g["start"]))
    cds = lib.cds(gff)
    pairs, doubled = [], set()
    for i, a in enumerate(gs):
        for b in gs[i + 1:]:
            # sorted by contig, strand, start: past this point nothing can overlap a
            if b["seqid"] != a["seqid"] or b["strand"] != a["strand"] or b["start"] > a["end"]:
                break
            shared = [(max(s1, s2), min(e1, e2)) for s1, e1 in cds.get(a["id"], []) for s2, e2 in cds.get(b["id"], [])
                      if s1 <= e2 and s2 <= e1]
            if shared:
                lo, hi = min(x for x, _ in shared), max(y for _, y in shared)
                doubled |= {a["id"], b["id"]}
                pairs.append(f"{a['id']} / {b['id']} ({a['seqid']}:{lo}-{hi}, CDS shared)")
    return lib.report("overlapping_genes", not pairs,
                      [f"{len(pairs)} same-strand pairs sharing CDS among {len(gs)} genes "
                       f"({len(doubled)} genes in a pair)", *pairs[:30]],
                      score=100 * (len(gs) - len(doubled)) / len(gs))


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
