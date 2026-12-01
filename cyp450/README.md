# cyp450: checks on the CYP gene sets

Checks for the CYP (cytochrome P450) gene sets that cyp-extraction-proteome writes.
Run the commands below from this folder (`fly-validation/cyp450/`).
One type of validation per file, in `checks/`. Each check prints
`[PASS]`, `[FAIL]` or `[INFO]` and a few detail lines. Each file's docstring
gives the question, the source, how it works and its limits.

## Input

One CYP GFF named `<STEM>.gff`, with gene lines plus their mRNA/exon/CDS
lines, such as `/fly-data/species/<STEM>/cypome-via-proteome/<STEM>.gff`. The stem picks the genome.

Proteins are not re-translated. They are looked up by mRNA ID in
`/fly-data/species/<STEM>/proteome-via-gffread/<STEM>.faa` (gffread, from the same GFFs and assemblies), so
the checks test the gene set, not our translation.

Predicted genes match FlyBase genes by overlap on the same contig and strand.
IDs and names differ between routes; coordinates do not.

## Run

    python3 checks/drosophila_melanogaster/dmel_recall.py /fly-data/species/DROSOPHILA_MELANOGASTER/cypome-via-proteome/DROSOPHILA_MELANOGASTER.gff
    checks/run_all.sh /fly-data/species/DROSOPHILA_MELANOGASTER/cypome-via-proteome/DROSOPHILA_MELANOGASTER.gff

`checks/run_all.sh` runs every check except `cross_method` (it takes two GFFs). The checks
are in three folders:

- `checks/all/`: any genome (slow ones in `checks/all/slow/`).
- `checks/subset/`: genomes with a published reference (`good2014_species_count`: the 12
  species in Good 2014). Other genomes get INFO.
- `checks/drosophila_melanogaster/`: melanogaster only, against FlyBase. `run_all.sh` skips
  them for other genomes.

Exit status = number of FAILs.

Most checks also print a score, the percentage of the items they test that are fine
(e.g. `[FAIL] protein_length  score 89.2%`). Its definition for each check is in [CHECKS.md](CHECKS.md#scores).
`run_every_species.py` writes `results/cyp450_all_species.tsv` (PASS/FAIL), `results/cyp450_all_species_scores.tsv`
(scores) and `results/cyp450_check_summary.tsv` (PASS/FAIL counts plus mean/median/min score per check).

### Quick and slow checks

Four checks in `checks/all/slow/` take about 2 min each (130 s alone on Amiota
communis, ~250 s with 12 jobs in parallel): `clan_proportions`, `stable_single_copy`,
`halloween_genes`, `cyp18a1_cyp306a1_neighbours`. Each names every gene by
phmmer against the 87 melanogaster P450s; phmmer runs one search per gene
(~1.6 s each). Every other check takes under 5 s
(hmmsearch/hmmalign checks 2-4 s, the rest under 1 s).

    checks/run_all.sh --quick X.gff                        # quick only, ~30 s
    checks/run_all.sh --slow X.gff                         # slow only, ~9 min
    python3 checks/run_every_species.py --quick            # 301 species, quick only
    python3 checks/run_every_species.py --slow --jobs 6    # slow only
    python3 checks/run_every_species.py --route cypome-via-hog --quick   # the cypome-via-hog GFFs; output in results/cypome-via-hog/

Without a flag both run. The species tables are always built from every check on disk.

    python3 checks/all/cross_method.py /fly-data/species/X/cypome-via-proteome/X.gff /bioinformatics/cypome/via-annotation/gff/X.gff

## Checks

Each check is described in detail in [CHECKS.md](CHECKS.md).

"Ours" = a threshold we chose, not one from a paper. Good = Good et al.
2014 (GBE 6:1118). Dermauw = Dermauw et al. 2020.

| File | Question | Source | Pass rule |
|---|---|---|---|
| cyp_count_range | Plausible gene count? | Good Fig. 5 (74-94), widened (ours) | 70-100 genes |
| good2014_species_count | Count matches Good for the 12 species? | Good Fig. 5 | within 3; INFO for other genomes |
| clan_proportions | Clans in plausible numbers? | Dermauw clans; ranges ours | every clan in range, every gene has a hit |
| stable_single_copy | 30 stable P450s once each? | Good Table 1 | 29 exactly once (Cyp6a22 reported, not tested) |
| halloween_genes | Ecdysone P450s: how many copies? | Good Table 1 | INFO only: copy numbers (expected 1 each of 4, 1-2 Cyp307a); tables cyp450_halloween_*.tsv |
| cyp18a1_cyp306a1_neighbours | Ancient pair still adjacent? | Dermauw p.12 | same contig, opposite strands, gap <= 50 kb |
| pf00067_domain | P450 domain present? | Pfam gathering threshold | every gene |
| protein_length | Plausible length? | Dermauw (~500 aa); cutoffs ours | >= 90% within 400-650 aa |
| internal_stop | Isoform with no internal stop? | ours | >= 97% of genes |
| start_methionine | Isoform starting with M? | ours | >= 97% of genes |
| isoform_count | Which genes have several proteins? | Good, Dermauw | INFO only |
| overlapping_genes | Same locus annotated twice? | ours | no same-strand overlaps |
| non_p450_names | Non-P450 names (reductase, b5...)? | reference/non_p450_terms.txt | none |
| motif_c_helix_wxxxr | WxxxR at PF00067 cols 95, 99 | measured on melanogaster (93%) | >= 88% of genes |
| motif_k_helix_exxr | ExxR at cols 330, 333 | measured (97%) | >= 92% |
| motif_perf | PERF at cols 385, 387, 388 | measured (97%) | >= 92% |
| motif_heme_loop | FxxGxRxC at cols 404-411 | measured (97%) | >= 92% |
| motif_heme_cysteine | Heme Cys at col 411 | measured (98%) | >= 93% |
| dmel_recall | All 87 FlyBase P450s found? | FlyBase FBgg0001222 | 87/87 |
| dmel_clan_recall | Any clan missed? | FlyBase clan groups | every clan complete |
| dmel_precision | Every gene a FlyBase P450? | FlyBase, minus 4 broken loci | no false positives |
| dmel_one_to_one | Split or merged models? | FlyBase | none |
| dmel_cyp6a_cluster | Cyp6a cluster whole and in order? | Good, Dermauw | each once, in order |
| hog_label | Do the annotation's HOG codes call these genes P450s? | hog= codes, labelled by product text (reference/hog_labels.tsv) | >= 90% of genes with a HOG code in a cyp HOG; INFO for melanogaster (no codes) |
| cross_method | Where do two routes disagree? | - | INFO only |

Motifs are read at fixed PF00067 model columns after hmmalign, not by regex:
short motifs occur by chance, and their position varies between P450s.
Motif thresholds are the melanogaster rate minus 5 points.

## reference/

What the checks compare against.

- `flybase_cyps.tsv`: the 87 genes of FlyBase gene group FBgg0001222, with
  clans. From cyp-extraction's old validate_dmel.py.
- `flybase_not_in_group.tsv`: 4 broken P450 loci FlyBase excludes (Cyp6t2,
  Cyp6a15, Cyp9f3, Cyp6a16). `dmel_precision.py` reads it.
- `dmel_cyp_proteins.faa`: longest protein of each of the 87; the phmmer
  checks name genes by their best hit here (E <= 1e-10).
- `non_p450_terms.txt`: regexes for names that are not P450s.
- `lib.py`: shared helpers every check imports (reading GFFs and proteins, the FlyBase set, hmmer/phmmer, the report format). No check logic.
- `hog_labels.tsv`: every HOG code in the 301 annotations, labelled cyp / mixed / not_cyp / unscored by the share of its genes named P450. `hog_label.py` reads it.
- `make_hog_labels.py`: writes `hog_labels.tsv` (about 3.5 min). Rerun if the annotations change.
- `make_dmel_reference.py`: writes `dmel_cyp_proteins.faa`. Rerun if
  `flybase_cyps.tsv` or the melanogaster proteome changes.

## Papers

Good et al. 2014 and Dermauw et al. 2020 are in
`/root/projects/clutter/cyp-papers.tar.gz`.
