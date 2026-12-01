"""Shared helpers for the checks: reading GFFs, proteins, and the FlyBase truth set.

This file is deliberately only input/output and tool runners. It reads GFF
genes and mRNAs, FASTA files, proteins by mRNA ID and the FlyBase reference
with coordinates; it wraps hmmsearch, hmmalign and phmmer; and it prints one
report format. No check logic lives here, so each check's reasoning stays
visible in its own file.

Input contract. Every check takes one CYP GFF named <STEM>.gff, with gene
lines plus their mRNA/exon/CDS lines, such as /fly-data/species/<STEM>/cypome-via-proteome/<STEM>.gff.
The stem picks the genome. Proteins are not re-translated from the GFF: they
are looked up by mRNA ID in /fly-data/species/<STEM>/proteome-via-gffread/<STEM>.faa (made by gffread from
the same GFFs and assemblies). So the checks test the gene set, not our
translation.

Matching genes. Predicted genes are matched to FlyBase genes by overlap on the
same contig and the same strand (overlaps()). Coordinates are the only thing
all methods share; IDs and names differ between routes. Genes overlapping on
opposite strands are different genes, so they do not match.
"""
import csv
import os
import re
import subprocess
import sys
from collections import defaultdict
from pathlib import Path
from urllib.parse import unquote

HERE = Path(__file__).resolve().parent
REFERENCE = HERE   # lib.py sits in reference/, next to the files it reads
FLY = Path("/fly-data/species")   # /fly-data/species/<STEM>/{genome-via-dhakad-paper,proteome-via-gffread,cypome-via-proteome,cypome-via-hog}/; shared files in /fly-data/shared/
# The full melanogaster annotation, used for FlyBase gene coordinates.
# Override with the DMEL_GFF environment variable.
DMEL_GFF = Path(os.environ.get("DMEL_GFF", FLY / "DROSOPHILA_MELANOGASTER" / "genome-via-dhakad-paper" / "DROSOPHILA_MELANOGASTER_final.gff"))


def attributes(field):
    """GFF column 9 -> dict. Values are URL-decoded; the first of a repeated key wins."""
    d = {}
    for pair in field.strip().split(";"):
        if "=" in pair:
            k, v = pair.split("=", 1)
            d.setdefault(k, unquote(v))
    return d


def stem_of(gff):
    """The genome name from a GFF path: DROSOPHILA_MELANOGASTER(_final).gff -> DROSOPHILA_MELANOGASTER."""
    return Path(gff).name.split(".")[0].removesuffix("_final")


def genes(gff):
    """The GFF's gene features: list of dicts id, seqid, start, end, strand, attrs."""
    out = []
    for line in open(gff):
        c = line.rstrip("\n").split("\t")
        if len(c) == 9 and c[2] == "gene":
            a = attributes(c[8])
            out.append({"id": a.get("ID"), "seqid": c[0], "start": int(c[3]), "end": int(c[4]),
                        "strand": c[6], "attrs": a})
    # Stop rather than report on zero genes, which would look like a real result.
    if not out:
        sys.exit(f"{gff}: no gene lines")
    return out


def mrnas(gff):
    """mRNA ID -> gene ID."""
    out = {}
    for line in open(gff):
        c = line.split("\t")
        if len(c) == 9 and c[2] == "mRNA":
            a = attributes(c[8])
            out[a.get("ID")] = a.get("Parent")
    return out


def cds(gff):
    """gene ID -> list of (start, end) of the CDS pieces of all its mRNAs."""
    parent, rows = {}, []
    for line in open(gff):
        c = line.split("\t")
        if len(c) == 9 and c[2] in ("mRNA", "CDS"):
            a = attributes(c[8])
            if c[2] == "mRNA":
                parent[a.get("ID")] = a.get("Parent")
            else:
                rows.append((a.get("Parent", ""), int(c[3]), int(c[4])))
    out = {}
    for p, start, end in rows:
        for m in p.split(","):
            out.setdefault(parent.get(m), []).append((start, end))
    return out


def mrna_attributes(gff):
    """mRNA ID -> its attributes dict (Parent = gene ID; hog, product where the annotation has them)."""
    out = {}
    for line in open(gff):
        c = line.split("\t")
        if len(c) == 9 and c[2] == "mRNA":
            a = attributes(c[8])
            out[a.get("ID")] = a
    return out


def hog_labels():
    """HOG code -> row of reference/hog_labels.tsv (made by make_hog_labels.py)."""
    return {r["hog"]: r for r in csv.DictReader(open(REFERENCE / "hog_labels.tsv"), delimiter="\t")}


def read_fasta(path):
    """Yield (name, full header, sequence); name is the header's first word."""
    name, hdr, seq = None, None, []
    for line in open(path):
        if line.startswith(">"):
            if name:
                yield name, hdr, "".join(seq)
            hdr = line[1:].rstrip("\n")
            name, seq = hdr.split()[0], []
        else:
            seq.append(line.strip())
    if name:
        yield name, hdr, "".join(seq)


def proteins(gff):
    """mRNA ID -> (gene ID, protein) for the GFF's mRNAs, from /fly-data/species/<STEM>/proteome-via-gffread/<STEM>.faa.
    Final stop '*' removed.

    Looked up by mRNA ID, not translated here, so every route is judged on the
    same gffread proteins. Only the final '*' goes; an internal '*' stays, so
    internal_stop can see it."""
    m = mrnas(gff)
    if not m:
        sys.exit(f"{gff}: no mRNA lines")
    faa = FLY / stem_of(gff) / "proteome-via-gffread" / f"{stem_of(gff)}.faa"
    if not faa.exists():
        sys.exit(f"no proteome for {stem_of(gff)}: {faa}")
    out = {}
    for name, _, seq in read_fasta(faa):
        if name in m:
            out[name] = (m[name], seq[:-1] if seq.endswith("*") else seq)
    return out


def longest_per_gene(prots):
    """gene ID -> (mRNA ID, protein): each gene's longest isoform.

    Protein checks use one protein per gene, so a gene with several isoforms
    is not counted several times. The longest is the one most likely to be
    complete (Dermauw et al. 2020: RefSeq P450 isoforms are often truncated)."""
    best = {}
    for mid, (gid, seq) in prots.items():
        if gid not in best or len(seq) > len(best[gid][1]):
            best[gid] = (mid, seq)
    return best


def flybase_cyps():
    """FBgn -> dict(symbol, cyp_name, clan): the 87 FlyBase P450s.

    reference/flybase_cyps.tsv is FlyBase gene group FBgg0001222, which FlyBase
    builds from the InterPro P450 signature, following Dermauw et al. 2020."""
    rows = csv.DictReader((l for l in open(REFERENCE / "flybase_cyps.tsv") if not l.startswith("#")),
                          delimiter="\t")
    return {r["fbgn"]: r for r in rows}


def dmel_reference():
    """Every melanogaster gene (from DMEL_GFF) with its FBgn; FlyBase CYPs carry cyp_name/clan.

    The truth TSV has names but no coordinates, so coordinates come from the
    annotation, joined on the FBgn in each gene's dbxref. Non-P450 genes are
    kept too (fbgn None): dmel_precision uses them to name what a false
    positive sits on."""
    fb = flybase_cyps()
    out = []
    for line in open(DMEL_GFF):
        c = line.split("\t")
        if len(c) != 9 or c[2] != "gene":
            continue
        a = attributes(c[8])
        fbgn = next((x for x in re.findall(r"FLYBASE:(FBgn\d+)", a.get("dbxref", "")) if x in fb), None)
        g = {"id": a["ID"], "seqid": c[0], "start": int(c[3]), "end": int(c[4]), "strand": c[6],
             "label": a.get("gene_name") or a.get("Name") or a["ID"], "fbgn": fbgn}
        if fbgn:
            g.update(fb[fbgn])
        out.append(g)
    return out


def overlaps(a, b):
    """Same contig, same strand, and the intervals share at least one base."""
    return a["seqid"] == b["seqid"] and a["start"] <= b["end"] and b["start"] <= a["end"] \
        and a["strand"] == b["strand"]


def hmmer_domains(seqs, hmm, extra=()):
    """hmmsearch --cut_ga of {name: protein} against an HMM; returns {name: [(hmm_from, hmm_to, score)]}."""
    import tempfile
    with tempfile.TemporaryDirectory() as t:
        faa = f"{t}/q.faa"
        with open(faa, "w") as f:
            for n, s in seqs.items():
                # HMMER rejects '*' inside a sequence; X keeps length and positions.
                f.write(f">{n}\n{s.replace('*', 'X')}\n")
        subprocess.run(["hmmsearch", "--cut_ga", "--noali", "--cpu", "4", "--domtblout", f"{t}/d",
                        "-o", os.devnull, *extra, str(hmm), faa], check=True)
        out = defaultdict(list)
        for line in open(f"{t}/d"):
            if not line.startswith("#"):
                x = line.split()
                # domtblout columns: 0 target, 13 domain score, 15-16 model from/to
                out[x[0]].append((int(x[15]), int(x[16]), float(x[13])))
        return out


def phmmer_best_hits(seqs, db, evalue=1e-10):
    """phmmer {name: protein} against a protein FASTA; {name: (best target, bit score)}
    for queries with a hit at E <= evalue.

    Run against the 87 melanogaster P450s, this names each gene by its nearest
    melanogaster relative. It works within drosophilids. A gene with no
    melanogaster ortholog gets its closest relative, or no hit."""
    import tempfile
    with tempfile.TemporaryDirectory() as t:
        with open(f"{t}/q.faa", "w") as f:
            for n, s in seqs.items():
                f.write(f">{n}\n{s.replace('*', 'X')}\n")
        # one thread: the runners run many species at once (scores do not depend on threads)
        subprocess.run(["phmmer", "--noali", "--cpu", "1", "-E", str(evalue), "--tblout", f"{t}/t",
                        "-o", os.devnull, f"{t}/q.faa", str(db)], check=True)
        best = {}
        for line in open(f"{t}/t"):
            if not line.startswith("#"):
                x = line.split()
                # tblout columns: 0 target, 2 query, 5 full-sequence bit score
                target, query, score = x[0], x[2], float(x[5])
                if query not in best or score > best[query][1]:
                    best[query] = (target, score)
    return best


def report(name, passed, lines, score=None):
    """Print a check's result in one shape: a PASS/FAIL/INFO header, then detail lines.

    passed is True (PASS), False (FAIL) or None (INFO: nothing to judge).
    score is the percentage of the check's items that are fine (genes, or the
    named genes it tests), 0-100; None for checks with nothing to count
    (gene counts, a single gene pair, INFO). It goes on the header line as
    "score 95.2%", where run_every_species.py reads it.
    Returns the exit code: 1 only on FAIL, so run_all.sh can count failures."""
    status = {True: "PASS", False: "FAIL", None: "INFO"}[passed]
    print(f"[{status}] {name}" + (f"  score {score:.1f}%" if score is not None else ""))
    for l in lines:
        print(f"    {l}")
    return 0 if passed is not False else 1


def model_residues(seqs, hmm="/fly-data/shared/PF00067.hmm"):
    """hmmalign {name: protein} to PF00067; {name: list of residues per model column (1-based
    index i -> [i-1]), '-' where the protein has nothing aligned}.

    This puts every protein in one coordinate system, so a motif is read at
    fixed model columns (column 411 is the heme cysteine in every P450)
    instead of searched for with a regex."""
    import tempfile
    with tempfile.TemporaryDirectory() as t:
        with open(f"{t}/q.faa", "w") as f:
            for n, s in seqs.items():
                f.write(f">{n}\n{s.replace('*', 'X')}\n")
        a2m = subprocess.run(["hmmalign", "--trim", "--outformat", "A2M", hmm, f"{t}/q.faa"],
                             check=True, capture_output=True, text=True).stdout
    out, name = {}, None
    for line in a2m.splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0]
            out[name] = []
        else:
            # In A2M, upper case and '-' are model columns; lower case and '.'
            # are insertions between columns. Keeping only the first leaves
            # one character per model column.
            out[name] += [c for c in line.strip() if c.isupper() or c == "-"]
    return out
