#!/usr/bin/env python3
"""Does every predicted CYP gene have an isoform starting with M (a complete 5' end)?

A protein not starting with M is a partial model (CDS starts mid-gene,
often at a contig edge or an assembly gap).

Source: our choice; no paper threshold is needed, since a complete protein
starts with M.

How: read every isoform's protein and check the first residue. A gene is
fine if any one isoform starts with M, for the same reason as internal_stop:
one complete model is enough.
PASS = every gene. FAIL = any gene with no M-starting isoform; they are listed.

Limits: a model can start with M and still miss its true 5' end (an M
further in), so this only catches the obvious partial models.

Usage: python3 start_methionine.py STEM.gff
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent / "reference"))
import lib  # noqa: E402

from collections import defaultdict  # noqa: E402

def main(gff):
    iso = defaultdict(list)
    for _, (gid, seq) in lib.proteins(gff).items():
        iso[gid].append(seq.startswith("M"))
    bad = sorted(g for g, v in iso.items() if not any(v))
    return lib.report("start_methionine", not bad,
                      [f"{len(iso) - len(bad)}/{len(iso)} genes have an isoform starting with M",
                       f"no M start ({len(bad)}): {', '.join(bad[:30]) or '-'}"])


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
