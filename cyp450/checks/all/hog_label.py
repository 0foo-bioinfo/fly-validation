#!/usr/bin/env python3
"""Do the annotation's HOG codes agree that the predicted CYP genes are P450s?

Source: the hog= codes (hierarchical orthogroups) on mRNA lines of
/fly-data/species/<STEM>/genome-via-dhakad-paper/<STEM>_final.gff, labelled across all 301 genomes by
reference/make_hog_labels.py: a HOG is cyp when >= 90% of its genes with a
product text are named cytochrome P450 (mixed 0.5-0.9, not_cyp < 0.5,
unscored when no gene has a usable product). Independent of the PF00067
search the proteome route uses.

How:
1. Each CYP gene's HOGs = union of hog= over its mRNAs in the CYP GFF.
2. Gene category = best label among its HOGs: cyp > mixed > not_cyp >
   unscored; "no HOG" if no mRNA has a code.
3. Reverse: genes in the genome GFF with a cyp HOG that are not in the CYP
   GFF (possible misses). Listed only; they do not decide the result.
PASS = >= 90% of genes with a HOG code are in a cyp HOG (our threshold).
FAIL = below. INFO = no gene has a HOG code (DROSOPHILA_MELANOGASTER's
annotation has none).

Limits: HOG labels come from product texts, which most AUGUSTUS models lack,
so small or poorly annotated HOGs are unscored. A gene split across HOGs, or a
P450 fragment in a non-P450 HOG, shows up as a disagreement here. Shade
(Cyp314a1, HOG0014547) is labelled not_cyp: its product text is "ecdysone
20-monooxygenase", which the P450 regex does not match.

Usage: python3 hog_label.py STEM.gff
"""
import sys
from collections import defaultdict
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent / "reference"))
import lib  # noqa: E402

MIN_CYP = 0.9
RANK = ["cyp", "mixed", "not_cyp", "unscored"]
CAP = 25


def gene_hogs(mrna_attrs):
    """gene ID -> (set of HOG codes, set of product texts) over its mRNAs."""
    out = defaultdict(lambda: (set(), set()))
    for a in mrna_attrs.values():
        hogs, products = out[a.get("Parent")]
        if a.get("hog"):
            hogs.add(a["hog"])
        if a.get("product"):
            products.add(a["product"])
    return out


def describe(g, hogs, products, table):
    hs = ", ".join(f"{h} {table[h]['label']} {table[h]['n_cyp']}/{int(table[h]['n_cyp']) + int(table[h]['n_other'])}"
                   if h in table else f"{h} not in table" for h in sorted(hogs))
    return f"{g}: {hs or 'no HOG'}; product: {'; '.join(sorted(products)) or '-'}"


def main(gff):
    stem = lib.stem_of(gff)
    table = lib.hog_labels()
    cyp_genes = [g["id"] for g in lib.genes(gff)]
    ours = gene_hogs(lib.mrna_attributes(gff))

    by_cat = defaultdict(list)
    for g in cyp_genes:
        hogs = ours[g][0]
        labels = {table[h]["label"] if h in table else "unscored" for h in hogs}
        by_cat[next((r for r in RANK if r in labels), "no HOG")].append(g)

    with_hog = len(cyp_genes) - len(by_cat["no HOG"])
    counts = ", ".join(f"{r} {len(by_cat[r])}" for r in RANK + ["no HOG"])
    if not with_hog:
        return lib.report("hog_label", None, [f"{len(cyp_genes)} CYP genes, none with a HOG code ({stem})"])

    genome = gene_hogs(lib.mrna_attributes(lib.FLY / stem / "genome-via-dhakad-paper" / f"{stem}_final.gff"))
    misses = sorted(g for g, (hogs, _) in genome.items()
                    if g not in set(cyp_genes) and any(table.get(h, {}).get("label") == "cyp" for h in hogs))

    frac = len(by_cat["cyp"]) / with_hog
    lines = [f"{len(by_cat['cyp'])}/{with_hog} genes with a HOG code are in a cyp HOG ({frac:.0%}; need {MIN_CYP:.0%})",
             f"genes: {counts}"]
    for r in ["mixed", "not_cyp", "unscored", "no HOG"]:
        for g in by_cat[r][:CAP]:
            lines.append(f"{r}: {describe(g, *ours[g], table)}")
        if len(by_cat[r]) > CAP:
            lines.append(f"{r}: ... {len(by_cat[r]) - CAP} more")
    lines.append(f"not in cypome but in a cyp HOG ({len(misses)}):")
    lines += [f"  {describe(g, *genome[g], table)}" for g in misses[:CAP]]
    if len(misses) > CAP:
        lines.append(f"  ... {len(misses) - CAP} more")
    return lib.report("hog_label", frac >= MIN_CYP, lines, score=100 * frac)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
