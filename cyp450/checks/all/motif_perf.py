#!/usr/bin/env python3
"""Do the CYP proteins have the meander PERF motif?

P.RF after helix K (melanogaster variants: PERF, PDRF, PERW, PxNF, PxHF).

Source: the papers give PERF, PDRF, PERW and PxRF. The model columns, the
allowed residues and the 97% rate were measured by us on the 87 melanogaster
P450s. R, N or H is allowed at column 387 and F, W, Y or H at 388 because
melanogaster has PxNF and PxHF variants. The threshold is our choice: the
melanogaster rate minus 5 points.

How: each gene's longest protein is aligned to the Pfam P450 model PF00067
(hmmalign), and the residues at the motif's positions in the model are read.
1. Take each gene's longest protein (one per gene, most likely complete).
2. Align all of them to PF00067, so every P450 shares one coordinate
   system. A regex would match by chance, and the motif's position varies
   between P450s.
3. Read columns 385, 387 and 388 and check each against its allowed residues.
   Column 386 (the E/D of PERF) is not checked: it varies.
PASS = at least 92% of genes have the motif (97% of the 87
melanogaster P450s do). FAIL = fewer. Genes lacking it are listed with the
residues found ('-' = nothing aligned there).

Limits: motifs are soft evidence. Real P450s can diverge, and a real gene
with a bad model also fails here. So the check passes on a percentage, not
on every gene.

Usage: python3 motif_perf.py STEM.gff
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent / "reference"))
import lib  # noqa: E402

# position in the PF00067 model -> residues allowed there
MOTIF = {385: "P", 387: "RNH", 388: "FWYH"}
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
    return lib.report("motif_perf", pct >= PASS_PCT,
                      [f"{len(have)}/{len(proteins)} genes ({pct:.1f}%) have it; pass at {PASS_PCT}%",
                       f"lacking (residues found): {', '.join(lack[:30]) or '-'}"], score=pct)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
