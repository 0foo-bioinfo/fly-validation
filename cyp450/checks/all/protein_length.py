#!/usr/bin/env python3
"""Are the CYP proteins a plausible length?

P450s are about 500 aa (Dermauw et al. 2020); the 87 melanogaster ones are
483-589 aa. Shorter than SHORT is likely a fragment (a gene cut by an assembly
gap, or a missing exon); longer than LONG is likely two neighbouring P450s
fused into one model (Dermauw p.2 gives an example: honeybee CYP9S1 + 9R1).
Neither paper gives cutoffs: SHORT, LONG and PASS_PCT are ours, set well
outside the melanogaster range.

How: take each gene's longest isoform (the one most likely to be complete)
and sort genes into short, in range and long.
PASS = at least PASS_PCT% of genes within SHORT-LONG. FAIL = fewer.
The short and long genes are listed with their lengths.

Limits: a percentage, not every gene, because real fragments occur in
draft assemblies and a few real P450s may sit outside the window.

Usage: python3 protein_length.py STEM.gff
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent / "reference"))
import lib  # noqa: E402

SHORT, LONG, PASS_PCT = 400, 650, 90


def main(gff):
    lengths = {g: len(s) for g, (_, s) in lib.longest_per_gene(lib.proteins(gff)).items()}
    short = sorted((n, g) for g, n in lengths.items() if n < SHORT)
    long_ = sorted((n, g) for g, n in lengths.items() if n > LONG)
    ok_pct = 100 * (len(lengths) - len(short) - len(long_)) / len(lengths)
    return lib.report("protein_length", ok_pct >= PASS_PCT,
                      [f"{ok_pct:.1f}% of {len(lengths)} genes are {SHORT}-{LONG} aa (pass at {PASS_PCT}%)",
                       f"shorter than {SHORT} ({len(short)}): {', '.join(f'{g}({n})' for n, g in short[:20]) or '-'}",
                       f"longer than {LONG} ({len(long_)}): {', '.join(f'{g}({n})' for n, g in long_[:20]) or '-'}"], score=ok_pct)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
