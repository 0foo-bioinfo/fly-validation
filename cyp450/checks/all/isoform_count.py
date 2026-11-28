#!/usr/bin/env python3
"""Which CYP genes have several different protein isoforms?

Good et al. 2014 say Cyp4d1 is the only melanogaster P450 that is
alternatively spliced; Dermauw et al. 2020 add that most RefSeq P450
'isoforms' are wrong (cut short, or missing an exon). So extra isoforms are
worth a look, not a failure. The user also doubts the Cyp4d1 claim ("I find
it highly unlikely"), so there is no expected number to pass against.

How: group each gene's proteins and count the distinct sequences. Distinct
proteins, not mRNAs, because isoforms that differ only in UTRs make the same
protein and do not matter here.
INFO only: never PASS or FAIL. Lists the genes with the most isoforms first.

Usage: python3 isoform_count.py STEM.gff
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent / "reference"))
import lib  # noqa: E402
from collections import defaultdict  # noqa: E402


def main(gff):
    distinct = defaultdict(set)
    for gene, seq in lib.proteins(gff).values():
        distinct[gene].add(seq)
    multi = sorted((len(s), g) for g, s in distinct.items() if len(s) > 1)
    return lib.report("isoform_count", None,
                      [f"{len(multi)}/{len(distinct)} genes have more than one distinct protein",
                       ", ".join(f"{g}({n})" for n, g in reversed(multi[-30:])) or "-"])


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
