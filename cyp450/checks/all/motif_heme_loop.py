#!/usr/bin/env python3
"""Do the CYP proteins have the heme-binding loop FxxGxRxC?

F..G.R.C just before helix L; it holds the heme.

Source: the motif is textbook P450 biology. The model columns, the allowed
residues and the 97% rate were measured by us on the 87 melanogaster P450s.
F or Y is allowed at column 404 because all CYP301A have Y there (Dermauw et
al. 2020, p.15); column 409 allows any basic residue (R, H or K). The threshold
is our choice: the melanogaster rate minus 5 points.

How: each gene's longest protein is aligned to the Pfam P450 model PF00067
(hmmalign), and the residues at the motif's positions in the model are read.
1. Take each gene's longest protein (one per gene, most likely complete).
2. Align all of them to PF00067, so every P450 shares one coordinate
   system. A regex like F..G.R.C would match by chance elsewhere, and the
   motif's position varies between P450s.
3. Read columns 404, 407, 409 and 411 and check each against its allowed
   residues.
PASS = at least 92% of genes have the motif (97% of the 87
melanogaster P450s do). FAIL = fewer. Genes lacking it are listed with the
residues found ('-' = nothing aligned there).

Limits: motifs are soft evidence. Real P450s can diverge, and a real gene
with a bad model also fails here. So the check passes on a percentage, not
on every gene.

Usage: python3 motif_heme_loop.py STEM.gff
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent / "reference"))
import lib  # noqa: E402

# position in the PF00067 model -> residues allowed there
MOTIF = {404: "FY", 407: "G", 409: "RHK", 411: "C"}
PASS_PCT = 92


def main(gff):
    proteins = {gene: seq for gene, (_, seq) in lib.longest_per_gene(lib.proteins(gff)).items()}
    aligned = lib.model_residues(proteins)
    have, lack = [], []
    for gene in proteins:
        residues = aligned.get(gene, [])
        # one character per motif column; '-' if the alignment is too short to reach it
        found = "".join(residues[pos - 1] if len(residues) >= pos else "-" for pos in MOTIF)
        if all(r in allowed for r, allowed in zip(found, MOTIF.values())):
            have.append(gene)
        else:
            lack.append(f"{gene}({found})")
    pct = 100 * len(have) / len(proteins)
    return lib.report("motif_heme_loop", pct >= PASS_PCT,
                      [f"{len(have)}/{len(proteins)} genes ({pct:.1f}%) have it; pass at {PASS_PCT}%",
                       f"lacking (residues found): {', '.join(lack[:30]) or '-'}"], score=pct)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
