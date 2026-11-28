#!/usr/bin/env python3
"""Do any two predicted CYP genes overlap on the same strand?

Overlapping gene models on one strand are usually the same locus annotated
twice (two pipelines, or a split model), which double-counts a CYP.

Source: our choice. It exists for every genome because the _final GFFs merge
RefSeq with AUGUSTUS models; in melanogaster this made Cyp6a9 count twice
(gene-G00000008877 sits on it). dmel_one_to_one sees that only in
melanogaster; this check sees it anywhere.

How: sort genes by contig, strand and start, then compare each gene with the
next one. Opposite-strand overlaps are left alone: they are different genes.
PASS = none. FAIL = any overlapping pair; they are listed with the shared region.

Limits: only neighbours in sort order are compared, so if three genes pile up
the pairs reported are A/B and B/C, not A/C. Each pile still shows up.

Usage: python3 overlapping_genes.py STEM.gff
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent / "reference"))
import lib  # noqa: E402


def main(gff):
    gs = sorted(lib.genes(gff), key=lambda g: (g["seqid"], g["strand"], g["start"]))
    pairs = []
    for a, b in zip(gs, gs[1:]):
        if lib.overlaps(a, b):
            pairs.append(f"{a['id']} / {b['id']} ({a['seqid']}:{max(a['start'], b['start'])}-{min(a['end'], b['end'])})")
    return lib.report("overlapping_genes", not pairs,
                      [f"{len(pairs)} overlapping same-strand pairs among {len(gs)} genes", *pairs[:30]])


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
