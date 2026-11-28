#!/usr/bin/env python3
"""Is the number of CYP genes plausible for a drosophilid?

Good et al. 2014 (GBE 6:1118, Fig. 5) counted 74-94 functional P450s in the 12
sequenced Drosophila species. For other drosophilids, LOW-HIGH below widens that
a little; the window is our choice, not the paper's.

How: count the gene lines in the GFF.
PASS = count within LOW-HIGH. FAIL = outside it.

Limits: a coarse sanity check. Only gross misses (a route that loses a
whole clan) or gross inflation (pseudogenes, double-annotated loci) fail
here; good2014_species_count is the tighter test for the 12 species.

Usage: python3 cyp_count_range.py STEM.gff
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent / "reference"))
import lib  # noqa: E402

LOW, HIGH = 70, 100


def main(gff):
    n = len(lib.genes(gff))
    return lib.report("cyp_count_range", LOW <= n <= HIGH,
                      [f"{n} CYP genes; expected {LOW}-{HIGH} (12 Drosophila species: 74-94)"])


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
