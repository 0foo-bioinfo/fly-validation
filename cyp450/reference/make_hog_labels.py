#!/usr/bin/env python3
"""Label every HOG code in the genome annotations as cyp / mixed / not_cyp / unscored.

The annotation (/fly-data/species/<STEM>/genome-via-dhakad-paper/<STEM>_final.gff) puts hog=<code> on
mRNA lines (not gene lines, not every isoform). Many mRNAs also carry a
product= text. Across all genomes, a HOG whose genes are named P450s is a
P450 orthogroup. checks/all/hog_label.py uses this table.

Product label (the project's convention): URL-decode, "_" -> " ", strip a
trailing ", transcript variant X"; then
  cyp      /cytochrome[ _]p450/i and not /reductase/i, or a Halloween P450, whose
           product is named after the gene or enzyme (phantom, disembodied,
           shadow, shade, spook, spookier, ecdysone 20-monooxygenase)
  unknown  empty, or /^(putative )?(uncharacteri[sz]ed|hypothetical)|unknown function|^LOC\\d+$/i
  other    anything else
Gene label: cyp if any mRNA is cyp, else other if any is other, else unknown.
A gene's HOGs are the union over its mRNAs; it counts once per HOG.
HOG label: purity = n_cyp / (n_cyp + n_other), unknowns left out;
cyp >= 0.9, mixed 0.5-0.9, not_cyp < 0.5, unscored if n_cyp + n_other = 0.

Output: reference/hog_labels.tsv
(hog, n_genomes, n_genes, n_cyp, n_other, n_unknown, purity, label).
Takes a few minutes (18 GB of GFF, one process per genome).

Usage: python3 reference/make_hog_labels.py [--jobs 8]
"""
import argparse
import re
import sys
from collections import Counter, defaultdict
from multiprocessing import Pool
from pathlib import Path
from urllib.parse import unquote

sys.path.insert(0, str(Path(__file__).resolve().parent))
import lib  # noqa: E402

OUT = lib.REFERENCE / "hog_labels.tsv"
CYP = re.compile(r"cytochrome[ _]p450", re.I)
REDUCTASE = re.compile(r"reductase", re.I)
HALLOWEEN = re.compile(r"^(phantom|disembodied|shadow|shade|spook|spookier|ecdysone 20-monooxygenase)\b", re.I)
UNKNOWN = re.compile(r"^(putative )?(uncharacteri[sz]ed|hypothetical)|unknown function|^LOC\d+$", re.I)
VARIANT = re.compile(r", transcript variant \S+$")


def product_label(product):
    p = VARIANT.sub("", unquote(product or "").replace("_", " ")).strip()
    if (CYP.search(p) and not REDUCTASE.search(p)) or HALLOWEEN.search(p):
        return "cyp"
    if not p or UNKNOWN.search(p):
        return "unknown"
    return "other"


def scan(gff):
    """One genome: {hog: Counter(cyp/other/unknown)} over its genes."""
    hogs, labels = defaultdict(set), defaultdict(set)   # gene -> hogs, gene -> product labels
    for line in open(gff):
        c = line.split("\t")
        if len(c) != 9 or c[2] != "mRNA":
            continue
        a = lib.attributes(c[8])
        g = a.get("Parent")
        labels[g].add(product_label(a.get("product")))
        if a.get("hog"):
            hogs[g].add(a["hog"])
    out = defaultdict(Counter)
    for g, hs in hogs.items():
        lab = "cyp" if "cyp" in labels[g] else "other" if "other" in labels[g] else "unknown"
        for h in hs:
            out[h][lab] += 1
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=8)
    a = ap.parse_args()
    gffs = sorted(lib.FLY.glob("*/genome-via-dhakad-paper/*_final.gff"))
    total, genomes = defaultdict(Counter), Counter()
    with Pool(a.jobs) as pool:
        for i, per in enumerate(pool.imap_unordered(scan, gffs), 1):
            for h, c in per.items():
                total[h].update(c)
                genomes[h] += 1
            print(f"\r{i}/{len(gffs)} genomes", end="", file=sys.stderr, flush=True)
    print(file=sys.stderr)
    labels = Counter()
    with open(OUT, "w") as f:
        f.write("hog\tn_genomes\tn_genes\tn_cyp\tn_other\tn_unknown\tpurity\tlabel\n")
        for h in sorted(total):
            c = total[h]
            scored = c["cyp"] + c["other"]
            purity = c["cyp"] / scored if scored else None
            label = ("unscored" if purity is None else "cyp" if purity >= 0.9
                     else "mixed" if purity >= 0.5 else "not_cyp")
            labels[label] += 1
            f.write(f"{h}\t{genomes[h]}\t{sum(c.values())}\t{c['cyp']}\t{c['other']}\t{c['unknown']}\t"
                    f"{'' if purity is None else f'{purity:.3f}'}\t{label}\n")
    print(f"{len(gffs)} genomes, {len(total)} HOGs: {dict(labels)} -> {OUT}")


if __name__ == "__main__":
    main()
