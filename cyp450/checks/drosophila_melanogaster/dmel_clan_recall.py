#!/usr/bin/env python3
"""D. melanogaster: is any P450 clan missed more than the others?

The 87 FlyBase P450s fall in four clans: CYP2 (7), CYP3 (36), CYP4 (32) and
mitochondrial (12). The clans come from FlyBase's clan subgroups, recorded in
reference/flybase_cyps.tsv. A method that misses e.g. the mitochondrial clan
(genes named dib, shd, sad, not Cyp...) shows up here, where overall recall
would hide it.

How: same matching as dmel_recall (found = a predicted gene overlaps it,
same strand), counted per clan.
PASS = every clan complete. FAIL = any clan with a miss; the misses are listed.

Limits: as for dmel_recall, overlap only says the locus was found.

Usage: python3 dmel_clan_recall.py DROSOPHILA_MELANOGASTER.gff
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent / "reference"))
import lib  # noqa: E402


def main(gff):
    predicted = lib.genes(gff)
    flybase = [g for g in lib.dmel_reference() if g["fbgn"]]
    lines, complete, rates = [], True, []
    for clan in ("CYP2", "CYP3", "CYP4", "mito"):
        members = [cyp for cyp in flybase if cyp["clan"] == clan]
        missed = [cyp["cyp_name"] for cyp in members if not any(lib.overlaps(cyp, p) for p in predicted)]
        complete = complete and not missed
        rates.append(100 * (len(members) - len(missed)) / len(members))
        lines.append(f"{clan:<5} {len(members) - len(missed)}/{len(members)}   missed: {', '.join(missed) or '-'}")
    # score: the worst clan, since the question is whether any clan is missed
    return lib.report("dmel_clan_recall", complete, lines, score=min(rates))


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
