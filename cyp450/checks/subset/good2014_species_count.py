#!/usr/bin/env python3
"""For the 12 Drosophila species curated by hand in Good et al. 2014, does the
CYP gene count match theirs?

Counts are functional P450s from Good et al. 2014 (GBE 6:1118, Fig. 5).
Pseudogenes are not in them: D. sechellia has 14 more, D. willistoni 8 more,
so a method that counts pseudogenes will come out high there. This is a
known pipeline failure: Dermauw et al. 2020 (p.4) note that automatic
prediction gave sechellia 9 MORE P450s than melanogaster, from counting
pseudogenes.

How: look up the genome (the GFF stem) in GOOD_2014 and compare the number
of gene lines. TOLERANCE is our choice.
PASS = within TOLERANCE of the paper's count. FAIL = further off.
Other genomes: INFO only.

Usage: python3 good2014_species_count.py STEM.gff
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent / "reference"))
import lib  # noqa: E402

# keys are GFF stems, so they must match the file names exactly
GOOD_2014 = {
    "DROSOPHILA_MELANOGASTER": 87, "DROSOPHILA_SIMULANS": 88, "DROSOPHILA_SECHELLIA": 74,
    "DROSOPHILA_YAKUBA": 86, "DROSOPHILA_ERECTA": 88, "DROSOPHILA_ANANASSAE": 92,
    "DROSOPHILA_PSEUDOOBSCURA": 79, "DROSOPHILA_PERSIMILIS": 79, "DROSOPHILA_WILLISTONI": 94,
    "DROSOPHILA_MOJAVENSIS": 76, "DROSOPHILA_VIRILIS": 80, "DROSOPHILA_GRIMSHAWI": 83,
}
TOLERANCE = 3


def main(gff):
    stem, n = lib.stem_of(gff), len(lib.genes(gff))
    if stem not in GOOD_2014:
        return lib.report("good2014_species_count", None, [f"{stem} is not one of the 12 species; {n} genes"])
    expected = GOOD_2014[stem]
    return lib.report("good2014_species_count", abs(n - expected) <= TOLERANCE,
                      [f"{n} CYP genes; Good 2014: {expected} (pass within +/-{TOLERANCE})"])


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
