#!/usr/bin/env python3
"""Do the CYP proteins have the heme-binding cysteine?

The one cysteine that ligates the heme iron. A protein without it cannot work as a P450.

Source: the motif is textbook P450 biology (Dermauw et al. 2020 calls the
Cys "universal"). The model column, the allowed residue and the 98% rate
were measured by us on the 87 melanogaster P450s. The threshold is our
choice: the melanogaster rate minus 5 points.

How: each gene's longest protein is aligned to the Pfam P450 model PF00067
(hmmalign), and the residues at the motif's positions in the model are read.
1. Take each gene's longest protein (one per gene, most likely complete).
2. Align all of them to PF00067. Every P450 then shares one coordinate
   system: model column 411 is the heme Cys in all of them, wherever it sits
   in the protein. A regex cannot do this; short motifs occur by chance and
   their position varies between P450s.
3. Read column 411 and check it is C.
PASS = at least 93% of genes have the motif (98% of the 87
melanogaster P450s do). FAIL = fewer. Genes lacking it are listed with the
residue found ('-' = nothing aligned there, e.g. a truncated protein).

Limits: motifs are soft evidence. The Cys has been lost in at least 6
arthropod lineages (Dermauw et al. 2020; none in Diptera), and a real gene
with a bad model also fails here. So the check passes on a percentage, not
on every gene.

Usage: python3 motif_heme_cysteine.py STEM.gff
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent / "reference"))
import lib  # noqa: E402

# position in the PF00067 model -> residues allowed there
MOTIF = {411: "C"}
PASS_PCT = 93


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
    return lib.report("motif_heme_cysteine", pct >= PASS_PCT,
                      [f"{len(have)}/{len(proteins)} genes ({pct:.1f}%) have it; pass at {PASS_PCT}%",
                       f"lacking (residues found): {', '.join(lack[:30]) or '-'}"], score=pct)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
