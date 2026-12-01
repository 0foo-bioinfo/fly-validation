#!/usr/bin/env python3
"""Run every single-genome check on every species in /fly-data, in parallel.

Each (species, check) pair is one job: python3 checks/<folder>/<check>.py
/fly-data/species/<STEM>/cypome-via-proteome/<STEM>.gff. Same choice of checks as run_all.sh:
all/ and subset/ for every species, drosophila_melanogaster/ only for
DROSOPHILA_MELANOGASTER, cross_method never (it takes two GFFs).
Quick checks sit in <folder>/, slow ones (phmmer, ~2 min each) in <folder>/slow/;
--quick or --slow runs only that set. The tables are always built from every
check and every species on disk.

Output, in results/ next to checks/:
  raw/<STEM>/<check>.txt     the check's full output, then a last line "# exit <code>"
  cyp450_all_species.tsv     one row per species, one column per check: PASS, FAIL,
                             INFO or ERROR (crashed or timed out)
  cyp450_all_species_scores.tsv  same shape, the check's score: % of its items that are fine
                             (blank for checks with no score: counts, the gene pair, INFO)
  cyp450_check_summary.tsv   one row per check: how many species PASS / FAIL / INFO / ERROR,
                             and the mean, median and lowest score over the species
  cyp450_halloween_counts.tsv   one row per species: copies of each Halloween gene
  cyp450_halloween_summary.tsv  one row per Halloween gene: how many species have 0, 1, 2
                             and 3+ copies, and the mean copy number
and per species:
  raw/<STEM>/summary.tsv     per species: check, status, score, first detail line
Next to each species' data, only the finished validation output (no temp or partial files):
  /fly-data/species/<STEM>/validations/cyp450/<check>.txt and summary.tsv, copied from raw/<STEM>/

Resumable: a pair whose raw file ends in "# exit" is not run again, so a
stopped run picks up where it left off. --redo-errors reruns the ERROR ones.

--route picks which CYP GFFs to check: cypome-via-proteome (default, /fly-data/species/<STEM>/cypome-via-proteome/) or another
folder next to it, e.g. cypome-via-hog. Another route's output goes to results/<route>/ and
/fly-data/species/<STEM>/validations/cyp450-<route>/, with the same file names, so routes never mix.

Usage:  python3 checks/run_every_species.py [--route cypome-via-hog] [--jobs 6] [--only STEM ...] [--redo-errors] [--quick | --slow]
"""
import argparse
import csv
import re
import shutil
import statistics
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

CHECKS = Path(__file__).resolve().parent
RESULTS = CHECKS.parent / "results"   # results/<route>/ for routes other than cypome (main sets it)
ROUTE = "cypome-via-proteome"
FLY = Path("/fly-data/species")
TIMEOUT = 3600   # seconds per check; the phmmer checks take a few minutes


def checks_for(stem, speeds=("quick", "slow")):
    groups = ["all", "subset"] + (["drosophila_melanogaster"] if stem == "DROSOPHILA_MELANOGASTER" else [])
    dirs = [g if s == "quick" else f"{g}/slow" for s in speeds for g in groups]
    return [p for d in dirs for p in sorted((CHECKS / d).glob("*.py")) if p.stem != "cross_method"]


def status_of(text):
    """PASS/FAIL/INFO from the check's header line; ERROR if it crashed, timed out or printed none."""
    if not text.rstrip().endswith(("# exit 0", "# exit 1")):
        return "ERROR"
    for line in text.splitlines():
        if line.startswith(("[PASS]", "[FAIL]", "[INFO]")):
            return line[1:5]
    return "ERROR"


def score_of(text):
    """The "score 95.2%" on the check's header line, as a float; None if there is none."""
    for line in text.splitlines():
        if line.startswith(("[PASS]", "[FAIL]", "[INFO]")):
            return float(line.split("score ")[1].rstrip("%")) if "  score " in line else None
    return None


HALLOWEEN = [("phantom", "Cyp306a1"), ("disembodied", "Cyp302a1"), ("shadow", "Cyp315a1"),
             ("shade", "Cyp314a1"), ("spook", "Cyp307a1"), ("spookier", "Cyp307a2"),
             ("spook_total", "Cyp307a")]


def halloween_counts(text):
    """{column: copies} from halloween_genes output lines like "phantom      Cyp306a1: 1"."""
    found = {cyp: int(n) for cyp, n in re.findall(r"^ {4}\S+\s+(Cyp\w+): (\d+)", text, re.M)}
    return {col: found[cyp] for col, cyp in HALLOWEEN if cyp in found}


def write_halloween(stems):
    """The Halloween copy numbers per species, and their spread over the species."""
    per = {}
    for s in stems:
        raw = RESULTS / "raw" / s / "halloween_genes.txt"
        if raw.exists() and status_of(raw.read_text()) != "ERROR":
            c = halloween_counts(raw.read_text())
            if len(c) == len(HALLOWEEN):
                per[s] = c
    cols = [c for c, _ in HALLOWEEN]
    with open(RESULTS / "cyp450_halloween_counts.tsv", "w") as f:
        f.write("stem\t" + "\t".join(cols) + "\n")
        for s in stems:
            f.write(s + "\t" + "\t".join(str(per[s][c]) if s in per else "" for c in cols) + "\n")
    with open(RESULTS / "cyp450_halloween_summary.tsv", "w") as f:
        f.write("gene\tspecies\tcopies_0\tcopies_1\tcopies_2\tcopies_3plus\tmean_copies\n")
        for c in cols:
            v = [per[s][c] for s in per]
            n = [sum(x == k for x in v) for k in (0, 1, 2)] + [sum(x >= 3 for x in v)]
            f.write(f"{c}\t{len(v)}\t" + "\t".join(map(str, n)) +
                    (f"\t{statistics.mean(v):.2f}" if v else "\t") + "\n")


def publish(stem, path):
    """Copy one finished output file next to the species' data."""
    d = FLY / stem / "validations" / ("cyp450" if ROUTE == "cypome-via-proteome" else f"cyp450-{ROUTE}")
    d.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(path, d / path.name)


def run(stem, check):
    out = RESULTS / "raw" / stem / f"{check.stem}.txt"
    gff = FLY / stem / ROUTE / f"{stem}.gff"
    t0 = time.time()
    try:
        r = subprocess.run([sys.executable, str(check), str(gff)], capture_output=True, text=True,
                           timeout=TIMEOUT)
        text = r.stdout + (r.stderr and f"\n# stderr\n{r.stderr}") + f"\n# exit {r.returncode}\n"
    except subprocess.TimeoutExpired:
        text = f"# timeout after {TIMEOUT}s\n"
    out.parent.mkdir(parents=True, exist_ok=True)
    part = out.with_suffix(".part")
    part.write_text(text)
    part.replace(out)
    publish(stem, out)
    return stem, check.stem, status_of(text), round(time.time() - t0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--route", default="cypome-via-proteome", help="CYP GFF folder under /fly-data/species/<STEM>/ (cypome-via-proteome, cypome-via-hog)")
    ap.add_argument("--only", nargs="*")
    ap.add_argument("--redo-errors", action="store_true")
    speed = ap.add_mutually_exclusive_group()
    speed.add_argument("--quick", action="store_true", help="only the quick checks")
    speed.add_argument("--slow", action="store_true", help="only the slow (phmmer) checks")
    a = ap.parse_args()
    global RESULTS, ROUTE
    ROUTE = a.route
    if ROUTE != "cypome-via-proteome":
        RESULTS = RESULTS / ROUTE
    speeds = ["quick"] if a.quick else ["slow"] if a.slow else ["quick", "slow"]
    all_stems = sorted(p.parent.parent.name for p in FLY.glob(f"*/{ROUTE}/*.gff") if p.stem == p.parent.parent.name)
    stems = [s for s in all_stems if s in a.only] if a.only else all_stems

    todo, done = [], 0
    for s in stems:
        for c in checks_for(s, speeds):
            raw = RESULTS / "raw" / s / f"{c.stem}.txt"
            if raw.exists() and not (a.redo_errors and status_of(raw.read_text()) == "ERROR"):
                done += 1
                continue
            todo.append((s, c))
    print(f"{len(stems)} species; {done} checks already done, {len(todo)} to run, {a.jobs} at a time",
          flush=True)

    t0 = time.time()
    with ThreadPoolExecutor(a.jobs) as pool:
        futures = [pool.submit(run, s, c) for s, c in todo]
        for i, f in enumerate(as_completed(futures), 1):
            stem, check, status, sec = f.result()
            print(f"{i}/{len(todo)} {stem} {check} {status} {sec}s  ({(time.time() - t0) / 60:.0f} min)",
                  flush=True)

    # the tables, from every raw file on disk (this run's and earlier ones), for every species,
    # so a run with --only does not shrink them
    stems = all_stems
    names = sorted({c.stem for s in stems for c in checks_for(s)})
    rows, score_rows = [], []
    counts = {n: {"PASS": 0, "FAIL": 0, "INFO": 0, "ERROR": 0, "missing": 0} for n in names}
    scores = {n: [] for n in names}
    for s in stems:
        row, score_row = {"stem": s}, {"stem": s}
        for n in names:
            raw = RESULTS / "raw" / s / f"{n}.txt"
            row[n] = score_row[n] = ""
            if n.startswith("dmel_") and s != "DROSOPHILA_MELANOGASTER":
                continue
            text = raw.read_text() if raw.exists() else ""
            st = status_of(text) if raw.exists() else "missing"
            row[n] = st
            counts[n][st] += 1
            sc = score_of(text) if st in ("PASS", "FAIL") else None
            if sc is not None:
                score_row[n] = f"{sc:.1f}"
                scores[n].append(sc)
        rows.append(row)
        score_rows.append(score_row)
    for s in stems:
        (RESULTS / "raw" / s).mkdir(parents=True, exist_ok=True)
        with open(RESULTS / "raw" / s / "summary.tsv", "w") as f:
            f.write("check\tstatus\tscore\tdetail\n")
            for c in checks_for(s):
                raw = RESULTS / "raw" / s / f"{c.stem}.txt"
                text = raw.read_text() if raw.exists() else ""
                detail = next((l.strip() for l in text.splitlines() if l.startswith("    ")), "")
                sc = score_of(text)
                f.write(f"{c.stem}\t{status_of(text) if raw.exists() else 'missing'}\t"
                        f"{'' if sc is None else f'{sc:.1f}'}\t{detail}\n")
        publish(s, RESULTS / "raw" / s / "summary.tsv")
    with open(RESULTS / "cyp450_all_species.tsv", "w") as f:
        w = csv.DictWriter(f, ["stem"] + names, delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    with open(RESULTS / "cyp450_all_species_scores.tsv", "w") as f:
        w = csv.DictWriter(f, ["stem"] + names, delimiter="\t")
        w.writeheader()
        w.writerows(score_rows)
    with open(RESULTS / "cyp450_check_summary.tsv", "w") as f:
        f.write("check\tPASS\tFAIL\tINFO\tERROR\tmissing\tmean_score\tmedian_score\tmin_score\n")
        for n in names:
            c, sc = counts[n], scores[n]
            stats = (f"{statistics.mean(sc):.1f}\t{statistics.median(sc):.1f}\t{min(sc):.1f}" if sc
                     else "\t\t")
            f.write(f"{n}\t{c['PASS']}\t{c['FAIL']}\t{c['INFO']}\t{c['ERROR']}\t{c['missing']}\t{stats}\n")
    write_halloween(stems)
    errors = sum(c["ERROR"] for c in counts.values())
    print(f"done: {len(stems)} species, {errors} ERROR -> {RESULTS}/cyp450_all_species.tsv", flush=True)
    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(main())
