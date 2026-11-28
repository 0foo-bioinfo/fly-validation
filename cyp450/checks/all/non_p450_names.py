#!/usr/bin/env python3
"""Are any predicted CYP genes named as something that is not a P450?

Text matching on 'P450'/'cytochrome' also catches P450 reductase, cytochrome
b5, cytochrome c oxidase and the like. The terms are in reference/non_p450_terms.txt.
Reads the gene line and its mRNAs' name/product/description fields.

Source: our choice of terms, from the names that text search pulls in by
mistake.

How:
1. Join the name-like fields (FIELDS) of each gene line and of its mRNA
   lines into one text per gene. The product is often only on the mRNA.
2. Search that text for any of the terms (case-insensitive regexes).
PASS = none. FAIL = any gene matching; the matched term and text are shown.

Limits: only as good as the names. Unnamed AUGUSTUS models pass by default,
and the domain checks are the real test for those.

Usage: python3 non_p450_names.py STEM.gff
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent / "reference"))
import lib  # noqa: E402

import re  # noqa: E402

FIELDS = ("Name", "gene_name", "gene", "product", "description", "Note")

def main(gff):
    terms = [l.strip() for l in open(lib.REFERENCE / "non_p450_terms.txt") if l.strip() and not l.startswith("#")]
    pat = re.compile("|".join(terms), re.I)
    text = {}
    for line in open(gff):
        c = line.split("\t")
        if len(c) == 9 and c[2] in ("gene", "mRNA"):
            a = lib.attributes(c[8])
            # collect text under the gene: its own ID, or an mRNA's Parent
            gid = a.get("ID") if c[2] == "gene" else a.get("Parent")
            text[gid] = text.get(gid, "") + " " + " ".join(a.get(k, "") for k in FIELDS)
    bad = [f"{g}: {pat.search(t).group(0)!r} in '{t.strip()[:100]}'" for g, t in text.items() if pat.search(t)]
    return lib.report("non_p450_names", not bad, [f"{len(bad)}/{len(text)} genes carry a non-P450 name", *bad[:30]],
                      score=100 * (len(text) - len(bad)) / len(text))


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
