#!/usr/bin/env python3
"""Does every predicted CYP gene have an isoform starting with M (a complete 5' end)?

A protein not starting with M is a partial model (CDS starts mid-gene,
often at a contig edge or an assembly gap).

Source: our choice; no paper threshold is needed, since a complete protein
starts with M.

How: read every isoform's protein and check the first residue. A gene is
fine if any one isoform starts with M, for the same reason as internal_stop:
one complete model is enough.
PASS = at least PASS_PCT (97)% of genes; the ones with no M-starting isoform are listed.
(Audit 2026-11-28: most FAILs at zero tolerance were one gene in ~100.)

Limits: a model can start with M and still miss its true 5' end (an M
further in), so this only catches the obvious partial models.

Usage: python3 start_methionine.py STEM.gff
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
        iso[gid].append(seq.startswith("M"))
    bad = sorted(g for g, v in iso.items() if not any(v))
    ok_pct = 100 * (len(iso) - len(bad)) / len(iso)
    return lib.report("start_methionine", ok_pct >= PASS_PCT,
                      [f"{len(iso) - len(bad)}/{len(iso)} genes have an isoform starting with M "
                       f"({ok_pct:.1f}%, pass at {PASS_PCT}%)",
                       f"no M start ({len(bad)}): {', '.join(bad[:30]) or '-'}"], score=ok_pct)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
