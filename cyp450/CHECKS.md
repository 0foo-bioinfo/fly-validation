# cyp450 checks in detail

This page describes every check in `checks/`. For each one it gives the question,
the source, how the check works, the pass rule, and its limits. For input files and how to run the checks, see
[README.md](README.md). Each section is a summary of that file's docstring.
The docstring is the authority if the two ever disagree.

"Ours" = a threshold we chose, not one from a paper. Good = Good et al. 2014
(GBE 6:1118). Dermauw = Dermauw et al. 2020.

Every check prints `[PASS]`, `[FAIL]` or `[INFO]` plus detail lines, and
exits 1 on FAIL and 0 otherwise.

## Scores

Besides PASS/FAIL, most checks print a **score**: the percentage of the items it
tests that are fine. It appears on the header line, e.g.
`[FAIL] protein_length  score 89.2%`. The score shows how close a FAIL came, or
how much room a PASS has. `run_every_species.py` collects the scores into
`results/cyp450_all_species_scores.tsv` (species × check) and adds the mean, median and
lowest score per check to `results/cyp450_check_summary.tsv`.

| Check | Score = % of ... |
|---|---|
| motif_* (5 checks) | genes whose longest protein has the motif |
| protein_length | genes 400-650 aa |
| internal_stop | genes with an isoform free of internal stops |
| start_methionine | genes with an isoform starting with M |
| pf00067_domain | genes hitting PF00067 |
| hog_label | genes with a HOG code that are in a cyp HOG |
| non_p450_names | genes without a non-P450 name |
| overlapping_genes | genes not in any same-strand CDS-sharing pair |
| stable_single_copy | the 29 tested stable P450s found exactly once |
| dmel_recall | the 87 FlyBase P450s found |
| dmel_clan_recall | the worst clan's recall (the check asks whether any clan is missed) |
| dmel_precision | predicted genes that are not false positives |
| dmel_one_to_one | FlyBase P450s neither split nor merged |
| dmel_cyp6a_cluster | the 9 cluster genes matched exactly once (the order is pass/fail only) |

The pass rule is still what decides PASS or FAIL. For the percentage checks it
is a threshold on this same score, e.g. protein_length passes at >= 90.
For the others, any shortfall from 100% is a FAIL.

The following have **no score**, because they have nothing to count as a share:
cyp_count_range and good2014_species_count (the measure is a gene count, shown in the detail line),
clan_proportions (four ranges plus a no-hit list), cyp18a1_cyp306a1_neighbours (one
pair), and the INFO-only halloween_genes (it reports copy numbers), isoform_count and cross_method.

## Shared conventions

- **Matching to FlyBase.** A predicted gene matches a FlyBase gene if they
  overlap on the same contig and strand. IDs and names differ between routes,
  but coordinates do not.
- **Proteins** are looked up by mRNA ID in `/fly-data/species/<STEM>/proteome-via-gffread/<STEM>.faa`
  (gffread). They are not translated again, so the checks test the gene set and not our translation.
- **"Any isoform" checks** (`internal_stop`, `start_methionine`, `pf00067_domain`):
  a gene is fine if one isoform is fine, because one good model is enough for
  the gene to be real.
- **"Longest isoform" checks** (length, motifs, phmmer naming) use each gene's
  longest protein, because it is the one most likely to be complete.
- **phmmer naming** (all slow checks): each gene takes the name, and the clan,
  of its best phmmer hit (E <= 1e-10) among the 87 melanogaster P450s in
  `reference/dmel_cyp_proteins.faa`. The three copy-counting checks first
  drop proteins under 300 aa, because fragments would count as extra copies.
- **Motifs** are read at fixed columns of the Pfam PF00067 model after
  `hmmalign`, not matched by regex. Short motifs occur by chance, and their
  position varies between P450s. Each motif threshold is the melanogaster rate
  minus 5 points. `-` in the output means nothing aligned at that column,
  e.g. a protein missing its N-terminal part.

## Contents

| Group | Checks |
|---|---|
| [Counts](#counts) | cyp_count_range, good2014_species_count |
| [Gene models](#gene-models) | pf00067_domain, protein_length, internal_stop, start_methionine, isoform_count, overlapping_genes, non_p450_names, hog_label |
| [Motifs](#motifs) | motif_c_helix_wxxxr, motif_k_helix_exxr, motif_perf, motif_heme_loop, motif_heme_cysteine |
| [Slow: named by phmmer](#slow-checks-named-by-phmmer) | clan_proportions, stable_single_copy, halloween_genes, cyp18a1_cyp306a1_neighbours |
| [Melanogaster vs FlyBase](#melanogaster-vs-flybase) | dmel_recall, dmel_clan_recall, dmel_precision, dmel_one_to_one, dmel_cyp6a_cluster |
| [Two routes compared](#two-routes-compared) | cross_method |

---

## Counts

### cyp_count_range
`checks/all/cyp_count_range.py`

- **Question:** Is the number of CYP genes plausible for a drosophilid?
- **Source:** Good Fig. 5 counted 74-94 functional P450s in 12 Drosophila
  species. The 70-100 window widens that a little and is ours.
- **How:** counts the gene lines in the GFF.
- **Pass:** 70 <= count <= 100.
- **Limits:** a coarse sanity check. It only fails on gross misses (a route that loses a
  whole clan) or gross inflation (pseudogenes, double-annotated loci). For the
  12 species, `good2014_species_count` is the tighter test.

### good2014_species_count
`checks/subset/good2014_species_count.py`

- **Question:** For the 12 species Good curated by hand, does our count match
  theirs?
- **Source:** Good Fig. 5 (functional P450s only):

  | Species | Count | Species | Count |
  |---|---|---|---|
  | melanogaster | 87 | pseudoobscura | 79 |
  | simulans | 88 | persimilis | 79 |
  | sechellia | 74 | willistoni | 94 |
  | yakuba | 86 | mojavensis | 76 |
  | erecta | 88 | virilis | 80 |
  | ananassae | 92 | grimshawi | 83 |

- **How:** looks up the GFF stem and compares the gene count with the table.
- **Pass:** within ±3 of the paper (the tolerance is ours). Any other genome gets INFO.
- **Limits:** Good's counts leave out pseudogenes (sechellia has 14 more,
  willistoni 8 more), so a route that keeps pseudogenes comes out high there.
  Dermauw p.4 describes the same failure: automatic prediction gave sechellia
  9 more P450s than melanogaster.

---

## Gene models

### pf00067_domain
`checks/all/pf00067_domain.py`

- **Question:** Does every gene carry the P450 domain (Pfam PF00067)?
- **Source:** Pfam's own gathering threshold (`--cut_ga`), so none of the thresholds are ours.
- **How:** runs `hmmsearch --cut_ga` on every isoform. A gene hits if any isoform
  hits. Testing only the longest isoform failed real genes whose longest
  isoform is a read-through. Example: Scaptomyza pallida gene-G00000003832
  has a 1,006-aa isoform with no domain and a 604-aa isoform that is a full P450.
  Genes with no protein in the proteome are also reported.
- **Pass:** every gene hits.
- **Limits:** a fragment can pass if enough of the domain is there;
  `protein_length` catches those. On the proteome route this check passes by
  construction, because that route selects genes with this same domain. It is a real test for the
  annotation and HOG routes.
- **Option:** `--hmm PATH` (default `/fly-data/shared/PF00067.hmm`).

### protein_length
`checks/all/protein_length.py`

- **Question:** Are the proteins a plausible length?
- **Source:** Dermauw says P450s are about 500 aa. The 87 melanogaster P450s
  are 483-589 aa. The cutoffs are ours, set well outside that range.
- **How:** sorts each gene's longest isoform into short (< 400 aa), in range,
  or long (> 650 aa). A short gene is likely a fragment (cut by an assembly
  gap, or missing an exon). A long gene is likely two neighbouring P450s fused
  into one model; Dermauw p.2 cites honeybee CYP9S1 + 9R1.
- **Pass:** at least 90% of genes are 400-650 aa. The short and long genes are listed.
- **Limits:** the rule is a percentage because real fragments occur in draft
  assemblies.

### internal_stop
`checks/all/internal_stop.py`

- **Question:** Does every gene have at least one isoform with no internal stop codon?
- **Source:** ours. A working P450 has no internal stop.
- **How:** looks for `*` in every isoform's protein (the terminal stop is
  already removed). A gene is broken only if every isoform has one, which points to
  a frameshift, a wrong exon, or a pseudogene.
- **Pass:** at least 97% of genes are fine. The broken ones are listed. An
  audit on 2026-11-28 found that most failures at zero tolerance were 1 gene in about 100.
- **Limits:** a frameshift in the reference sequence itself fails a real
  gene. Example: melanogaster Cyp6a20, whose GFF CDS is 1,505 bp (not a
  multiple of 3). NCBI fixes the base in its protein (NP_611002.3), but GFF
  coordinates cannot express that fix.

### start_methionine
`checks/all/start_methionine.py`

- **Question:** Does every gene have an isoform that starts with M, i.e. a complete 5' end?
- **Source:** ours. A complete protein starts with M.
- **How:** checks the first residue of every isoform. A gene passes if any isoform starts with M.
- **Pass:** at least 97% of genes. The genes with no M start are listed (same audit as above).
- **Limits:** a model can start with an M further in and still miss its true 5'
  end. This check only catches the obvious partial models, such as a CDS that starts at a
  contig edge or an assembly gap.

### isoform_count
`checks/all/isoform_count.py`

- **Question:** Which genes have several different protein isoforms?
- **Source:** Good says Cyp4d1 is the only alternatively spliced
  melanogaster P450. Dermauw says most RefSeq P450 "isoforms" are wrong (cut short or
  missing an exon). We doubt the Cyp4d1 claim, so there is no
  expected number.
- **How:** counts the distinct protein sequences per gene. It counts proteins, not mRNAs, because
  isoforms that differ only in their UTRs make the same protein.
- **Result:** INFO only. The genes with the most isoforms are listed first.

### overlapping_genes
`checks/all/overlapping_genes.py`

- **Question:** Do any two genes share coding sequence on the same strand,
  i.e. is the same locus annotated twice?
- **Source:** ours. The `_final` GFFs merge RefSeq with AUGUSTUS models. In
  melanogaster, this made Cyp6a9 count twice (gene-G00000008877 sits on it).
  `dmel_one_to_one` sees that only in melanogaster; this check sees it in any genome.
- **How:** takes every same-contig, same-strand pair whose spans overlap.
  The pair counts only if a CDS piece of one overlaps a CDS piece of the other.
  Genes nested in an intron, or touching only at their UTRs, are different genes. Opposite-strand
  overlaps are ignored. In the 2026-11-28 audit, 182 of 666 span-overlap pairs
  shared no CDS.
- **Pass:** no pair shares CDS. Failing pairs are listed with the shared region.

### non_p450_names
`checks/all/non_p450_names.py`

- **Question:** Is any gene named as something that is not a P450 (P450
  reductase, cytochrome b5, cytochrome c oxidase...)? Text searches for "P450" or
  "cytochrome" pull these in by mistake.
- **Source:** our term list, `reference/non_p450_terms.txt` (case-insensitive regexes).
- **How:** joins the gene's and its mRNAs' `Name`, `gene_name`, `gene`,
  `product`, `description` and `Note` fields, then searches that text for the terms.
  The mRNAs are included because the product is often only on the mRNA.
- **Pass:** no gene matches. Matches are shown with the matched term and text.
- **Limits:** the check is only as good as the names. Unnamed AUGUSTUS models pass by
  default, so the domain checks are the real test for those.

### hog_label
`checks/all/hog_label.py`

- **Question:** Do the annotation's HOG (hierarchical orthogroup) codes agree
  that these genes are P450s? This is independent of the PF00067 search.
- **Source:** the `hog=` codes on mRNA lines of
  `/fly-data/species/<STEM>/genome-via-dhakad-paper/<STEM>_final.gff`. `reference/make_hog_labels.py` labels each
  HOG across all 301 genomes by the share of its named genes that are called
  cytochrome P450:
  - **cyp** if the share is >= 90%
  - **mixed** if it is 50-90%
  - **not_cyp** if it is < 50%
  - **unscored** if no gene in the HOG has a usable product text
- **How:**
  1. A gene's HOGs are all the `hog=` codes on its mRNAs.
  2. The gene takes the best label among its HOGs, in the order cyp > mixed > not_cyp >
     unscored. A gene with no code is "no HOG".
  3. Genes in the genome GFF that sit in a cyp HOG but are missing from the CYP GFF are
     listed as possible misses. They don't affect the result.
- **Pass:** >= 90% of the genes that have a HOG code are in a cyp HOG (ours).
  INFO when no gene has a code; melanogaster has none.
- **Limits:** most AUGUSTUS models lack product texts, so small HOGs are often
  unscored. A gene split across HOGs, or a P450 fragment in a non-P450 HOG,
  shows up as a disagreement. Shade (Cyp314a1, HOG0014547) is labelled
  not_cyp because its product text, "ecdysone 20-monooxygenase", doesn't match
  the P450 regex.

---

## Motifs

All five checks follow the same steps:
1. Take each gene's longest protein.
2. Align all of them to PF00067 with `hmmalign`.
3. Read the residues at fixed model columns.

The rates and allowed residues were measured by us on the 87 melanogaster
P450s, and each threshold is that rate minus 5 points. Genes that lack the motif are
listed with the residues found. Motifs are soft evidence: real P450s diverge,
and a real gene with a bad model fails too. That is why every motif check passes on a percentage.

| Check | Motif | Role | PF00067 columns: allowed | dmel rate | Pass |
|---|---|---|---|---|---|
| motif_c_helix_wxxxr | WxxxR, helix C | R binds the heme propionate | 95: W; 99: R/H/K | 93% | >= 88% |
| motif_k_helix_exxr | ExxR, helix K | salt bridge that holds the fold | 330: E; 333: R | 97% | >= 92% |
| motif_perf | PERF, meander | after helix K | 385: P; 387: R/N/H; 388: F/W/Y/H | 97% | >= 92% |
| motif_heme_loop | FxxGxRxC, before helix L | holds the heme | 404: F/Y; 407: G; 409: R/H/K; 411: C | 97% | >= 92% |
| motif_heme_cysteine | heme Cys | ligates the heme iron | 411: C | 98% | >= 93% |

Notes:
- **WxxxR** is the least conserved of the five motifs.
- **PERF:** the papers give PERF, PDRF, PERW and PxRF. Melanogaster also has PxNF and PxHF,
  hence the wider sets at columns 387 and 388. Column 386 (the E/D) varies, so it isn't checked.
- **Heme loop:** Y is allowed at column 404 because every CYP301A has Y there (Dermauw p.15).
- **Heme Cys:** Dermauw calls it "universal". A P450 can't work without it,
  although it has been lost in at least 6 arthropod lineages (none of them Diptera).

---

## Slow checks: named by phmmer

These four checks live in `checks/all/slow/` and take about 2 minutes each, because phmmer runs one
search per gene (about 1.6 s each). Each one names genes by their nearest melanogaster
relative (see [Shared conventions](#shared-conventions)). That naming works within the drosophilids
but gets less sure with distance. Good names 5 Drosophila-subgenus clades
with no melanogaster ortholog (e.g. Dvir\GJ21709); their genes take a
neighbour's name or get no hit.

### clan_proportions
`checks/all/slow/clan_proportions.py`

- **Question:** Do the genes fall into the four insect P450 clans in plausible
  numbers?
- **Source:** the clans are from Dermauw, and the melanogaster counts from the FlyBase clan groups.
  The ranges are ours. The CYP3 maximum is the 95th percentile over the 301
  genomes (2026-11-28 audit; it was 50).

  | Clan | melanogaster | Allowed |
  |---|---|---|
  | CYP2 | 7 | 6-10 |
  | CYP3 | 36 | 25-58 |
  | CYP4 | 32 | 22-40 |
  | mito | 12 | 9-14 |

  CYP3 and CYP4 hold the families that expand and contract (Cyp6, Cyp4p,
  Cyp313a...), so their ranges are wide. CYP2 and mito are mostly conserved
  single-copy genes, so theirs are narrow.
- **How:** each gene takes the clan of its best hit, then the genes are counted per clan.
- **Pass:** every clan is within its range, and every gene has a hit. A gene with no hit is
  suspect: either it isn't a P450 or it is badly modelled.
- **Limits:** this check has no 300-aa filter. Outside Drosophila, a no-hit can be a real P450.

### stable_single_copy
`checks/all/slow/stable_single_copy.py`

- **Question:** Do the "stable" P450s each occur exactly once?
- **Source:** Good Table 1 lists 30 P450s that are single copy in all 12 species.
  They make the best yardstick for missed or duplicated genes, because the answer for each is 1.
- **How:** counts how many predicted genes (>= 300 aa) have each stable gene as their best hit.
  0 means missed. 2 or more means a split model, a duplicate model, or a real duplication.
- **Pass:** all 29 tested genes found exactly once. Cyp6a22 is reported but not
  tested: Cyp6a genes with no melanogaster ortholog take its name by
  nearest hit (79 species had an extra "Cyp6a22" in the 2026-11-28 audit).
- **Limits:** stability fades with distance; Dermauw gives a half-life of about 50 Myr.
  Expect a few misses outside the genus Drosophila.

### halloween_genes
`checks/all/slow/halloween_genes.py`

- **Question:** Are the Halloween genes, the P450s that make ecdysone, present? No fly
  can live without them, so a missing one points to a missed gene or a broken assembly.
- **Source:** Good Table 1.
- **How:** counts the genes (>= 300 aa) named after each Halloween gene:
  - phantom (Cyp306a1), disembodied (Cyp302a1), shadow (Cyp315a1) and shade (Cyp314a1):
    single copy in every Drosophila.
  - spook/spookier (Cyp307a1/a2): paralogs whose copy number varies, so they are
    reported apart and as a total.
- **Result:** INFO only, no PASS/FAIL: the copy numbers are the result. The
  first detail line has all of them, e.g. `phantom 1, disembodied 1, shadow 1, shade 1, spook(ier) 2`.
  Expected (Good 2014): 1 of each of the four and 1-2 Cyp307a in total; 0 means a miss
  (or a gap in the assembly), 2 or more a split or duplicate model.
  `run_every_species.py` collects the counts into `results/cyp450_halloween_counts.tsv`
  (species x gene) and `results/cyp450_halloween_summary.tsv` (per gene: species with
  0, 1, 2 and 3+ copies, and the mean).
- **Limits:** a truncated or fused model can take a neighbour's name and
  throw the counts off.

### cyp18a1_cyp306a1_neighbours
`checks/all/slow/cyp18a1_cyp306a1_neighbours.py`

- **Question:** Are Cyp18a1 and Cyp306a1 (phantom) still neighbours on opposite
  strands? The two arose by duplication and have stayed side by side for over 600 Myr
  (Dermauw p.12). The check tests that both genes were found and named right, and that
  the assembly keeps them together.
- **Source:** Dermauw calls the pair "head to head", but the melanogaster annotation
  has them tail to tail, with their 3' ends 105 bp apart. So the check requires opposite
  strands and adjacency, and only reports the orientation. The 50 kb maximum gap
  is ours and generous.
- **How:** finds the one Cyp18a1 and the one Cyp306a1 (each >= 300 aa), then compares contig,
  strand and the gap between them.
- **Pass:** one of each, on the same contig and opposite strands, within 50 kb.
  Zero or two copies of either is a FAIL.
- **Limits:** a pair split across two contigs fails even when both genes are fine.
  That is an assembly problem, not a gene-set problem.

---

## Melanogaster vs FlyBase

These checks are in `checks/drosophila_melanogaster/` and run only on
`DROSOPHILA_MELANOGASTER.gff`; `run_all.sh` skips them for every other genome. The truth set is the 87 genes of
FlyBase gene group FBgg0001222 (CYTOCHROME P450), in `reference/flybase_cyps.tsv`
with their clans. FlyBase builds the group from the InterPro P450 signature,
following Dermauw. The HOG-based route can't be scored here, because
melanogaster's GFF has no `hog=` codes.

### dmel_recall
- **Question:** Are all 87 FlyBase P450s in the GFF?
- **How:** a FlyBase P450 counts as found if any predicted gene overlaps it on the same strand.
- **Pass:** 87/87. Any misses are listed.
- **Limits:** overlap only shows that the locus was found, not that the model is right; the
  protein checks and `dmel_one_to_one` test the model. Known miss on the proteome route:
  Cyp6a20, whose 1,505-bp CDS has a 1-bp frameshift near codon 80. That is
  most likely a reference-sequence error, which NCBI fixes in NP_611002.3 but a GFF cannot express.

### dmel_clan_recall
- **Question:** Is any clan missed more than the others? CYP2 has 7, CYP3 36, CYP4 32 and
  mito 12. A route that misses the mitochondrial clan (genes named dib, shd and sad,
  not Cyp...) shows up here, where overall recall would hide it.
- **How:** the same matching as `dmel_recall`, counted per clan.
- **Pass:** every clan complete. The misses are listed by clan.

### dmel_precision
- **Question:** Is every predicted gene a FlyBase P450?
- **How:**
  1. A predicted gene that overlaps a FlyBase P450 (same strand) is fine.
  2. Any other gene is a false positive, unless it is one of the 4 broken loci that
     FlyBase excludes (`reference/flybase_not_in_group.tsv`: Cyp6t2, Cyp6a15, Cyp9f3 and
     Cyp6a16). Finding those isn't wrong; they just aren't functional P450s.
  3. Each false positive is listed with the melanogaster gene(s) it overlaps.
- **Pass:** no false positives.
- **Limits:** a model on the opposite strand of a real P450 counts as a false positive.
  That is intended, since it is a different gene.

### dmel_one_to_one
- **Question:** Is each FlyBase P450 exactly one predicted gene? Recall and
  precision can both be perfect while the count is still wrong.
- **How:** reports two problems:
  - **split:** one FlyBase P450 is covered by 2 or more predicted genes, e.g. Cyp6a9 on the
    proteome route (a RefSeq model plus AUGUSTUS gene-G00000008877).
  - **merged:** one predicted gene covers 2 or more FlyBase P450s, i.e. neighbours
    fused, a risk in tandem clusters like Cyp6a and Cyp313a.
- **Pass:** no splits and no merges.

### dmel_cyp6a_cluster
- **Question:** Is the Cyp6a cluster on 2R found whole and in order? Tandem clusters are
  where routes merge neighbours or lose copies, so this is the hardest local test.
- **Source:** Good and Dermauw give the order Cyp6a22, 6a17, 6a23, 6a19, 6a9, 6a20, 6a21, 6a8,
  then Cyp317a1.
- **How:** matches each cluster gene to the predicted genes that overlap it, then checks that the
  matched starts run in one direction along the contig. Either direction is accepted.
- **Pass:** each cluster gene is matched exactly once and in order. A FAIL names the problem:
  MISSING, matched twice (a split), or out of order.
- **Limits:** on the proteome route the check fails because of Cyp6a20 (see `dmel_recall`), a cause
  outside the method.

---

## Two routes compared

### cross_method
`checks/all/cross_method.py`

- **Question:** Where do two CYP GFFs for the same genome disagree?
- **Source:** none. It compares two of our routes with each other. For a genome with no truth set,
  this is the only way to see what one route finds that another doesn't.
- **How:** a gene in A is shared if any gene in B overlaps it on the same strand, and
  the other way round. The genes that only one route found are listed with their names.
- **Result:** INFO only, since neither GFF is the truth. `run_all.sh` skips this check because it takes two GFFs.
- **Usage:** `python3 checks/all/cross_method.py A/STEM.gff B/STEM.gff`
