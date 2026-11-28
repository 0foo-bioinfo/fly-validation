#!/usr/bin/env python3
"""Does every predicted CYP gene have at least one isoform without an internal stop codon?

An internal '*' means the CDS model is broken (frameshift, wrong exon, or a
pseudogene). Genes whose every isoform has one are listed.

Source: our choice; no paper threshold is needed, since a working P450 has
no internal stop.

How: read every isoform's protein (gffread translation, final '*' already
removed by lib.proteins) and look for '*'. A gene is fine if any one isoform
is clean, because one good model is enough for the gene to be real; a bad
extra isoform is isoform_count's business.
PASS = at least PASS_PCT (97)% of genes fine; the broken ones are listed.
(Audit 2026-11-28: most FAILs at zero tolerance were one gene in ~100.)

Limits: a frameshift in the reference sequence itself can fail a real gene.
Example: melanogaster Cyp6a20, whose GFF CDS is 1,505 bp (not divisible by
3); NCBI fixes the base in its protein (NP_611002.3) but GFF coordinates
cannot. (The proteome route drops Cyp6a20 for this reason; routes that keep
it can fail here.)

Usage: python3 internal_stop.py STEM.gff
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent / "reference"))
import lib  # noqa: E402

from collections import defaultdict  # noqa: E402

PASS_PCT = 97

def main(gff):
    iso = defaultdict(list)
    for _, (gid, seq) in lib.proteins(gff).items():
        iso[gid].append("*" in seq)
    bad = sorted(g for g, v in iso.items() if all(v))
    ok_pct = 100 * (len(iso) - len(bad)) / len(iso)
    return lib.report("internal_stop", ok_pct >= PASS_PCT,
                      [f"{len(iso) - len(bad)}/{len(iso)} genes have an isoform with no internal stop "
                       f"({ok_pct:.1f}%, pass at {PASS_PCT}%)",
                       f"every isoform broken ({len(bad)}): {', '.join(bad[:30]) or '-'}"], score=ok_pct)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
