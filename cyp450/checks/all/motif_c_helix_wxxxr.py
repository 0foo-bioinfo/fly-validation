#!/usr/bin/env python3
"""Do the CYP proteins have the helix C WxxxR motif?

W...R in helix C; the R binds the heme's propionate.

Source: the motif is textbook P450 biology. The model columns and the 93%
rate were measured by us on the 87 melanogaster P450s. Column 99 allows any
basic residue (R, H or K). The threshold is our choice: the melanogaster
rate minus 5 points.

How: each gene's longest protein is aligned to the Pfam P450 model PF00067
(hmmalign), and the residues at the motif's positions in the model are read.
1. Take each gene's longest protein (one per gene, most likely complete).
2. Align all of them to PF00067, so every P450 shares one coordinate
   system. A regex W...R would match by chance all over a protein.
3. Read columns 95 and 99 and check for W and a basic residue.
PASS = at least 88% of genes have the motif (93% of the 87
melanogaster P450s do). FAIL = fewer. Genes lacking it are listed with the
residues found ('-' = nothing aligned there, e.g. a protein missing its
N-terminal part).

Limits: motifs are soft evidence. This is the least conserved of the five
motifs, and a real gene with a bad model also fails here. So the check passes
on a percentage, not on every gene.

Usage: python3 motif_c_helix_wxxxr.py STEM.gff
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent / "reference"))
import lib  # noqa: E402

# position in the PF00067 model -> residues allowed there
MOTIF = {95: "W", 99: "RHK"}
PASS_PCT = 88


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
    return lib.report("motif_c_helix_wxxxr", pct >= PASS_PCT,
                      [f"{len(have)}/{len(proteins)} genes ({pct:.1f}%) have it; pass at {PASS_PCT}%",
                       f"lacking (residues found): {', '.join(lack[:30]) or '-'}"], score=pct)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
