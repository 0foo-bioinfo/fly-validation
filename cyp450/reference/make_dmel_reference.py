#!/usr/bin/env python3
"""Write reference/dmel_cyp_proteins.faa: the longest protein of each of the 87 FlyBase
P450s, from /fly-data/species/DROSOPHILA_MELANOGASTER/proteome-via-gffread/DROSOPHILA_MELANOGASTER.faa. Header: >cyp_name clan=.. fbgn=..
Used by the checks that assign other genomes' CYPs to a melanogaster family/clan.

Why: the phmmer checks (clan_proportions, halloween_genes, stable_single_copy,
cyp18a1_cyp306a1_neighbours) name each predicted gene by its best hit in this
file. The header's first word is the CYP name, so a phmmer hit reads directly
as a name, and clan= gives the clan without another lookup.

How:
1. Take the 87 FlyBase P450s with their annotation gene IDs (lib.dmel_reference).
2. Read the melanogaster proteome; each header's gene= field says which gene
   a protein belongs to.
3. Keep the longest protein per gene, for the same reason as
   lib.longest_per_gene: it is the most likely to be complete.
4. Replace the proteins listed in dmel_protein_fixes.faa (Cyp6a14, Cyp6a20)
   with NCBI's. Their genome CDS carries a reference-sequence indel, so the
   gffread protein is garbled (19 and 27 internal stops) and their orthologs
   in other species got the wrong name (simulans: Cyp6a14 -> Cyp6a13,
   Cyp6a20 -> Cyp6a19).
5. Write them sorted by CYP name, and print any of the 87 with no protein.

Rerun only if the truth TSV or the melanogaster proteome changes.

Usage: python3 reference/make_dmel_reference.py
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))   # lib.py is in this folder
import lib  # noqa: E402

ref = {g["id"]: g for g in lib.dmel_reference() if g["fbgn"]}
best = {}
for name, hdr, seq in lib.read_fasta(lib.FLY / "DROSOPHILA_MELANOGASTER" / "proteome-via-gffread" / "DROSOPHILA_MELANOGASTER.faa"):
    # header words after the name are key=value pairs, e.g. gene=gene-Dmel_CG45760
    gene = dict(t.split("=", 1) for t in hdr.split()[1:] if "=" in t).get("gene")
    if gene in ref:
        seq = seq.rstrip("*")
        if gene not in best or len(seq) > len(best[gene]):
            best[gene] = seq
fixes = {name: seq for name, _, seq in lib.read_fasta(lib.REFERENCE / "dmel_protein_fixes.faa")}
for gid in best:
    best[gid] = fixes.get(ref[gid]["cyp_name"], best[gid])
missing = set(ref) - set(best)
with open(lib.REFERENCE / "dmel_cyp_proteins.faa", "w") as f:
    for gid, seq in sorted(best.items(), key=lambda x: ref[x[0]]["cyp_name"]):
        g = ref[gid]
        f.write(f">{g['cyp_name']} clan={g['clan']} fbgn={g['fbgn']}\n{seq}\n")
print(f"{len(best)} proteins written; missing: {', '.join(ref[m]['cyp_name'] for m in missing) or '-'}")
