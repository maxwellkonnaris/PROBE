# PROBE: vary every step in all six workflows

This file replaces the earlier PROBE plan. Parts 0 and 1 of that plan are done.
Work on `feature/descriptive-results`.

Do one part at a time, in order. After each part: run the tests, commit, push and
stop, so it can be checked. Do not change the report layout. That comes later.

## Goal

For one 16S dataset, measure how much the cleaned count matrix, and the results
that use it, change across reasonable preprocessing choices. The answer is for
the dataset the user supplies, not a general claim.

## Terms

- Workflow: DADA2, UNOISE, OTU, Swarm, mothur or Deblur. All six are in the main
  comparison.
- Step: one stage between the FASTQ files and the cleaned count matrix.
- Setting: one value for a step.
- Standard pipeline: a workflow with the first setting of every step.
- Main setting: has an explicit source or source status. Used in every result.
- Candidate: support is still thin. Listed in the plan output, off by default,
  switched on with `--include-candidates`, and never mixed into the main results.

## Out of scope

- Removing features from the finished table by abundance or prevalence. Remove
  this as a varied step, and keep every feature.
- Rarefaction, normalization and the choice of differential abundance method. Keep
  these fixed.
- Reference-only clustering.

The minimum abundance used while making features stays in. It is part of UNOISE,
OTU, Swarm and Deblur, not a filter on the finished table.

---

## Part 1. Settings for every step and workflow

The first retained main value is the standard one. "(candidate)" marks thin support.

### Steps shared by all six workflows

| Step | Settings | When it applies |
|---|---|---|
| Primers | Cutadapt, error 0.1, drop reads without a primer; keep reads without a primer; error 0.2 (candidate) | Primers are supplied and still in the reads |
| Merged length | No check; keep only the user's expected range | The user gives a range. mothur always needs its own limit, see below |
| Non-target | Remove chloroplasts and mitochondria; keep all; also remove eukaryotes and unassigned | A taxonomy reference is supplied |
| Contaminants | decontam 0.1; decontam 0.5 | Negative controls are named |
| Reads from other samples | No correction; UNCROSS2 with f = 0.01 (unique dual indexes), 0.03 (combinatorial) or 0.05 (single) | The user states the index design. Run per sequencing run |
| Near-duplicates | LULU defaults as a separate comparison against the standard | Once per workflow outside the main results |

Apply shared cleanup to saved count tables. Run LULU only on the standard of each workflow, with role `lulu`. Its result is in `lulu_comparison.tsv`. It never contributes to the mixed set, matched effects, means, SDs or findings. Warn below ten retained samples (a PROBE heuristic). Baseline-only mode omits this comparison. An unavailable LULU dependency leaves the main comparison intact.

mothur uses the shared non-target step after counting.
Never remove Archaea unless the user asks.

### DADA2

| Step | Settings |
|---|---|
| Cut length | Quality cut capped at typical read length minus 10. Test 20 shorter and 20 longer. If 20 longer is infeasible, try 40 shorter. Use cuts within read lengths that leave at least 20 bases of overlap. If none fit, extend the higher-quality mate first to reach 20. Use median lengths with a warning at 12–19 bases, and stop below 12 |
| Expected errors (forward:reverse) | 2:2; 1:1; 2:5; 2:8 |
| truncQ | 2; 11 |
| Merging | minOverlap 12, maxMismatch 0; minOverlap 20 (candidate) |
| Error model | One per sequencing run. Standard model, or `makeBinnedQualErrfun` when the scores are binned and the installed DADA2 has it. If it is missing, warn. This is not varied |
| Samples | Independent; pseudo; pooled |
| Chimera method | Consensus for independent and pseudo; pooled for pooled. Not varied alone |
| minFoldParentOverAbundance | R default (1.5 for consensus, 2 for pooled); 1; 4 |

Do not offer a fold above 4 in the main comparison. DADA2's developer advises
against it.

### UNOISE and OTU

| Step | UNOISE | OTU |
|---|---|---|
| Merge mismatches | 10; 5; 30 | 10; 5; 30 |
| Expected errors | 1; 0.5; 0.01 per base | 1; 0.5; 0.01 per base |
| Minimum abundance | 8; 4; 10 | 2; 8 (candidate) |
| Identity | Exact | 97%; 99% |
| Chimeras | uchime3_denovo; then also uchime_ref | uchime_denovo; then also uchime_ref |
| Reads mapped back | All merged reads at 97%; filtered reads only; all merged reads at 100% (candidate) | All merged reads at the cluster identity; filtered reads only |

Counted abundance is pooled over all samples. Alpha stays at 2.

### Swarm

| Step | Settings |
|---|---|
| Merge mismatches | 10; 5; 30 |
| Quality | Its own rule: expected error per base at most 0.0002 for the seed. Not varied |
| Distance | 1. Not varied |
| Fastidious | On (recommended); off (tool default) |
| Cluster support | At least 3 reads or 2 samples; keep all clusters |
| Chimeras | uchime_denovo; then also uchime_ref |

### mothur

| Step | Settings |
|---|---|
| Ambiguous bases | 0. Not varied |
| Longest repeat of one base (maxhomop) | 8; 12 |
| Longest merged read, alignment start and end | From `mothur.tsv`. Not varied |
| Pre-clustering differences | 1 per 100 bases of the amplicon, rounded down with a minimum of 1 (PROBE rule), so 2 for 253 bases; one fewer (candidate); one more (candidate) |
| Chimeras | chimera.vsearch dereplicate=t (official tutorial); dereplicate=f (mothur default) |
| Clustering | OptiClust 0.03; 0.01 (candidate) |

mothur clusters the filtered alignment. For comparison with other workflows,
PROBE looks up each representative read name from `*.rep.fasta` in
`study.trim.contigs.fasta`. This restores the original start of the sequence.
OTUs with identical full contigs contribute to the same count. Missing names
stop that pipeline with an error.

For every workflow, PROBE reports the percentage of retained reads that
cannot be compared when it exceeds 10%. The denominator is assigned plus
`Unassigned` across main runs before common-sample exclusions. `Lost` reads
are excluded. Without a shared region the comparison is unavailable.

### Deblur

| Step | Settings |
|---|---|
| Input | Merged pairs, joined with VSEARCH as in the UNOISE workflow |
| Merge mismatches | 10; 5; 30 |
| Quality | `quality-filter q-score` at its defaults, on merged reads. Not varied |
| Trim length | The longest length that at least 90% of merged reads reach; 10 bases shorter (candidate) |
| Minimum reads over all samples | 10; 1 (candidate) |
| Minimum reads per sample | 2. Not varied |
| Chimeras | Built in. Not varied |

Move Deblur from "validation only" into the main comparison. The current code uses
forward reads only. Keep that as a separate comparison, never in the main one,
because it counts a different piece of the gene.

Deblur cuts every sequence to one length, so its sequences can't equal the
full-length ones. Compare it with the other workflows in three ways:
- By sequence: cut the other workflows' sequences to the same length and add the
  counts of sequences that become identical.
- In the 97% view.
- In the genus view.

In the full-length sequence view, write "different length" for Deblur. Never write
"not detected" or 0.

After DADA2 filtering, keep an empty sample as a zero row and record the
loss. Use negatives.tsv controls for decontam and save their counts and
tracking separately. Exclude controls from all biological summaries and tests.
If chimera.fa is missing, omit only the reference screen and record
"not varied: no chimera reference supplied". Report mothur exit codes and
the end of its output on failure.

### Missing programs

Planning lists missing programs, packages and files without failing. All six is the default. If a required program or reference file is missing, stop before the
run and list what is missing and which workflow needs it. Continue without a
workflow only when the user leaves it out with `--only`. State the workflows used
next to every result.

### Sources

Save the source with each setting, in `workflow_levels.tsv`.

| Setting | Source |
|---|---|
| DADA2 expected errors 2:2 and 2:5, pooling, consensus chimeras, expected length range | https://benjjneb.github.io/dada2/tutorial.html |
| DADA2 expected errors 2:8 | https://rdrr.io/github/claraqin/neonMicrobe/f/vignettes/process-16s-sequences.Rmd |
| DADA2 expected errors 1:1 | https://github.com/amoliverio/dada2_fiererlab |
| truncQ 11, one error model per run | https://benjjneb.github.io/dada2/bigdata_paired.html |
| Cut lengths 20 bases apart | DADA2's own two guides cut V4 reverse reads at 160 and 200: https://benjjneb.github.io/dada2/tutorial.html and https://benjjneb.github.io/dada2/bigdata_paired.html |
| Fold 1 | https://docs.qiime2.org/2024.10/plugins/available/dada2/denoise-paired/ |
| Fold 4, and not above | https://github.com/benjjneb/dada2/issues/2207 |
| 10 merge mismatches, UNOISE minimum 8, chimera methods | https://manpages.debian.org/testing/vsearch/vsearch.1.en.html |
| 5 merge mismatches | https://drive5.com/usearch/manual/merge_options.html |
| 30 merge mismatches, expected errors 1, mapping all merged reads | https://pmc.ncbi.nlm.nih.gov/articles/PMC6964864/ |
| Expected errors 0.5, reference chimera check after de novo | https://github.com/torognes/vsearch/wiki/VSEARCH-pipeline |
| 0.01 errors per base, UNOISE minimum 10, mapping filtered reads | https://github.com/YongxinLiu/EasyAmplicon/blob/master/pipeline_en.sh |
| UNOISE minimum 4, maxhomop 12 | https://www.australianmicrobiome.com/protocols/16sanalysisworkflow/ |
| Mapping at 97% | https://drive5.com/usearch/manual/cmd_otutab.html |
| 99% de novo OTUs | https://docs.qiime2.org/2024.10/tutorials/otu-clustering/ |
| Swarm settings | https://github.com/frederic-mahe/swarm/wiki/Fred%27s-metabarcoding-pipeline |
| mothur standard settings | https://mothur.org/wiki/miseq_sop/ |
| mothur dereplicate=f | https://mothur.org/wiki/chimera.vsearch/ |
| Deblur on merged pairs | https://docs.qiime2.org/2024.10/tutorials/read-joining/ |
| Deblur minimums | https://docs.qiime2.org/2024.10/plugins/available/deblur/denoise-16S/ |
| decontam 0.1 and 0.5 | https://benjjneb.github.io/decontam/vignettes/decontam_intro.html |
| UNCROSS2 values by index design | https://pipecraft2-manual.readthedocs.io/en/latest/postprocessing.html |
| LULU defaults | https://github.com/tobiasgf/lulu |

### Part 1 source rules

Keep these three settings in the main comparison with source `PROBE rule`.
They are design choices, not published recommendations.

- The quality-based DADA2 cut and its ±20-base alternatives depend on the
  dataset. The two guides use 160 and 200 reverse bases. Require at least 20
  bases of expected overlap and never extend beyond available read lengths.
- Deblur uses the longest length reached by at least 90% of merged reads.
- Swarm may keep all clusters after its fixed seed quality check.

Record source status separately from the URL in workflow_levels.tsv. When an
accessible page does not support a value, move it to candidate unless it is
the standard. Retain an unsupported standard with source `source needed`.
For an inaccessible page, preserve the planned tier and write `source not checked`.
List these cases and what could be verified after the part. Continue unless
a decision is indispensable.

#### Part 1 source review

- DADA2's tutorial gives an overlap allowance after trimming. It does not
  specify a 20-base `mergePairs` argument. That alternative is a candidate.
- The [soil study](https://doi.org/10.1186/s12866-024-03432-z) supports
  removing organelles, eukaryotes and unassigned sequences while retaining
  Archaea. This is a main setting.
- The mothur SOP supports one difference per 100 bp. PROBE rounds down,
  with a minimum of one. There is no region override.
- The four QIIME 2 sources were verified by the project owner for fold 1,
  OTU identity 99%, merged Deblur input and minimums 10 and 2.
- The original candidates stay outside the main results. They cover Cutadapt
  error 0.2, UNOISE recruitment at 100%, OTU minimum 8, adjacent mothur
  pre-clustering differences, OptiClust 0.01, a ten-base shorter Deblur cut
  and Deblur minimum 1.

### Tests for Part 1

- Every main setting has a source. A main setting without one is rejected.
- Candidates are absent unless `--include-candidates` is given.
- Standard DADA2, UNOISE and OTU counts on the existing test data don't change,
  except where this file changes a standard value. List those cases.
- After the mothur change, Archaea are kept unless removal is asked for.
- A Deblur sequence that equals the start of a full-length sequence is matched to
  it, and two sequences that become identical have their counts added.
- With any one of the six programs missing, the run stops and names it.

---

## Part 2. Which pipelines to run

Testing every combination isn't possible. For each workflow run:

1. The standard pipeline.
2. The standard pipeline with one setting changed, once for each other setting.
   This gives the effect of each step.
3. A mixed set of 16 pipelines, or fewer if fewer exist. Choose it with a saved
   seed so that each setting of a step appears about equally often. This
   shows whether a step's effect depends on the others.

Rules
- Use the mixed set, with the same number of pipelines from each workflow, for
  every mean and SD. If a workflow has fewer than 16, weight the workflows equally.
- Leave out invalid combinations before drawing the set.
- Save each stage with a hash of its inputs and settings. Never run the same work
  twice.
- Before starting, print the runs per workflow, how many are reused, and the
  estimated time.
- Write a coverage table with one row per step and one column per workflow. Each
  cell gives the settings compared, or "not varied" with the reason.

### Common samples (PROBE rule)

Within each dataset, first exclude full pipelines losing more than half of
the biological samples. Then omit any sample with zero assigned counts in
a remaining mixed or one-change pipeline from every comparison. Exactly
half is included in the second step. Stress, LULU and half-read runs cannot
exclude samples. Save names and loss counts in `comparison_exclusions.tsv`.
Keep the original counts in `native_counts.tsv`.

### Plan and execution

- In `design.tsv`, `choice` is the mixed set. The `comparison` column marks
  the standard and names the step in each one-change comparison. A row
  serving both purposes is executed once. Comparison-only rows use
  `matched`. Candidate and forward-only comparisons stay separate.
- The saved seed and workflow name determine the draw. Remove unavailable
  and infeasible levels first. Split rows sharing the same choices so far
  evenly among the next step's values. This gives unique configurations,
  with level counts differing by at most one for the eligible product.
  For incomplete products draw 500 seeded candidate sets and minimize the
  largest pairwise Cramér’s V among varying settings. Ties retain the first
  draw. For a complete product every order gives the same set. Save
  `max_cramers_v` in `workflow_plan.tsv`, using zero for fewer than two factors.
- Use finished mixed rows for means, SDs and variance shares. For a setting
  change, compare each alternative with the standard. Skip failed pairs.
- Run just one complementary pair of half-read controls per workflow, at
  its standard settings. Save the results in `standard_splits.tsv`. They
  estimate sampling variation at the standard only. Leave per-setting
  noise shares empty. Baseline-only plans and `--no-workflow-splits` omit
  these controls.
- Before execution, print the planned runs per workflow, overlap between
  the two sets, reuse of native results and a rough serial time budget.
  Save these with the seed in `workflow_plan.tsv`. The initial estimate
  allows 10 seconds plus 1 second per 10,000 fragments per native run,
  and 2 seconds per output. It is an uncalibrated planning assumption.
  Progress uses elapsed time once runs finish.
- `coverage.tsv` lists each step across all six workflows. A fixed or
  unavailable step gives its reason. Missing dependencies appear in
  `requirements.tsv` during planning.
- Store intermediates under `stages/` within the output folder. Record
  SHA-256 hashes of inputs and settings and reuse counts in `stages.tsv`.
  Reuse is local to this execution. The native mothur batch is one stage.
  Delete only the new run’s `stages/` after a successful report, unless
  `--keep-stages` was requested. Keep the manifest. Estimate working disk
  before running using 512 bytes per input fragment per native run and 128
  per output run. This rough budget excludes references and is not a limit.

### Tests for Part 2

- Each setting's count in the mixed set differs by at most 1 within a step, unless
  invalid combinations prevent it. Print any exception.
- The same seed gives the same set.
- A step whose settings are identical has an effect of exactly 0.
- Every step in the coverage table is filled in for all six workflows.

---

## Part 3. What to save for each dataset

| Output | For each feature and sample |
|---|---|
| Detected | Share of pipelines that find it |
| Sampled count | Mean and SD, with each pipeline's sampling depth |
| Estimated relative abundance | Mean and SD |
| Differential abundance (per feature) | Share of pipelines with the same direction, and share where it is significant |

- Calculate within each sample first. Never pool samples before calculating a
  variance.
- Split each variance into within workflows (same workflow, different settings)
  and between workflows. The two parts add up to the whole.
- Save the count table before and after the cleanup steps.
- Keep "not detected", "can't be compared" and "not run" as three different values.

### Saved results

- `cell_variability.tsv` records each sample and feature, including true
  zero counts. `detection_fraction` is the share of finished mixed runs
  detecting the feature. `detection_mean` weights workflows equally.
  For detection, counts and relative abundance, the within and between
  variance columns sum to the population variance across tested pipelines.
  Relative abundances are proportions. No sample pooling enters these SDs.
- `pipeline_depth.tsv` links each sample to the assigned depth in each
  mixed run and records exclusions or missing results. `sample_depth.tsv`
  summarizes depth across workflows with the same weights.
- `taxon_profiles.tsv` records each feature’s detection and finding state.
  `finding_stability.tsv` gives support for the more frequent nonzero sign
  and BH-adjusted p < 0.05 across finished mixed pipelines. Ties are marked.
  Zero effects support neither sign. Separate columns give the fractions
  among runs with both estimates available. No valid estimate leaves both
  fractions blank. A feature absent from a tested pipeline is `not detected`,
  an unavailable estimate is `can't be compared`, and an unrequested
  contrast is `not run`. The 97% view uses the `merged_` prefix.
- For FASTQ runs, `before_cleanup.tsv` contains the saved parent tables.
  Join `cleanup_parents.tsv` by run to compare them to `native_counts.tsv`
  after cleanup. Negative controls are in `negative_counts.tsv`.
  Imports cannot recover earlier processing stages.

### ALDEx3 effect estimates by pipeline

With `groups.tsv`, `--case` and `--control`, PROBE writes
`effect_estimates.tsv`. When 97% clustering is available it also writes
`merged_effect_estimates.tsv` from the ALDEx3 fits on merged counts.
Each file crosses the features detected in that dataset and resolution
with every finished main pipeline. Half-read controls, stress tests,
LULU and comparison-only runs are excluded. Identical count tables can
reuse a fit but retain separate rows.

Each row identifies the dataset, feature, workflow, run, settings (JSON),
case and control. Effects are log2 case minus control. The status is
`estimated`, `not detected` for a feature with no assigned reads in the run,
or `can't be compared` for a detected feature without a complete estimate.
The last status includes a reason. Both missing states leave all numeric
results blank. An estimated effect of zero remains zero.

The original ALDEx3 summaries remain in `mean_log2_effect`, `mean_hc3_se`
and `mc_effect_sd`. The last column uses the sample SD of the original
effects across Monte Carlo draws. The two-sided `p` and within-fit
Benjamini–Hochberg adjusted `q` also come directly from ALDEx3. For each
estimated row, `case_samples`, `control_samples`, `draws` and `gamma`
describe the fit after exclusions.

The scale wrapper returns the original `clr.sm` result s without drawing
new random numbers. For each chunk it recovers the coefficient shifts
with `solve(X %*% t(X), X %*% (s + colMeans(logComp, dims = 1)))`.
It concatenates chunks in draw order. For the condition coefficient let b
be its original effect in each draw, h its HC3 standard error and L the
recovered scale shift.

| Column | Calculation |
|---|---|
| `effect` | Mean of b − L. This removes finite-draw scale shifts from comparisons between pipelines. |
| `var_samples` | Mean of h² |
| `var_counts` | Sample variance of b − L across draws |
| `var_scale` | Gamma squared |
| `lower_95`, `upper_95` | Values x at which the average of `pt((x - b) / h, df)` is 0.025 and 0.975 |

The endpoints use the original effects, including scale shifts. A zero
standard error contributes a point mass. The bridge requests `df`.
ALDEx3 1.0.2 omits it from the result, so the fallback uses the same
residual degrees of freedom as its full-rank HC3 linear model, sample
count minus design rank. This includes subject effects for paired data.

The default stays at 128 draws. The report flags approximate endpoints
below 1,000 draws. Use `--da-draws 1000` for more draws. Two local
single-core fits per setting on the same 300 synthetic features and
16 samples, including R startup, took 2.025 and 2.033 seconds at 128
draws and 5.235 and 5.253 seconds at 1,000 draws. These timings are
specific to this machine and example.

### Taxonomy and genus

Put local DADA2 training files in `reads/taxonomy/` beside the study inputs.
For an imported workflow design use `taxonomy/` beside `design.tsv` and
`counts.tsv`. PROBE reads every eligible `.fa` and `.fa.gz` there, without
network access. Keep the release in the filename. The filename, including
extensions, is the database identifier. Run the usual workflow comparison,
for example `probe sensitivity --workflows --inputs reads --amplicon-length 260 -o out`
for a 260-base amplicon. No taxonomy flag is required.

#### Reference files

The [DADA2 training reference index](https://benjjneb.github.io/dada2/training.html)
links the three maintained genus training sets. Use the genus file from
each record.

| Database | Release record | Exact file |
|---|---|---|
| SILVA | [138.2](https://zenodo.org/records/14169026) | [silva_nr99_v138.2_toGenus_trainset.fa.gz](https://zenodo.org/records/14169026/files/silva_nr99_v138.2_toGenus_trainset.fa.gz) |
| Greengenes2 | [2024.09](https://zenodo.org/records/14169078) | [gg2_2024_09_toGenus_trainset.fa.gz](https://zenodo.org/records/14169078/files/gg2_2024_09_toGenus_trainset.fa.gz) |
| RDP | [Trainset 19](https://zenodo.org/records/14168771) | [rdp_19_toGenus_trainset.fa.gz](https://zenodo.org/records/14168771/files/rdp_19_toGenus_trainset.fa.gz) |
| GTDB | [R11-RS232, 15 April 2026](https://gtdb.ecogenomic.org/) · [representative files](https://data.gtdb.ecogenomic.org/releases/release232/232.0/genomic_files_reps/) | [bac120_ssu_reps_r232.fna.gz](https://data.gtdb.ecogenomic.org/releases/release232/232.0/genomic_files_reps/bac120_ssu_reps_r232.fna.gz) and [ar53_ssu_reps_r232.fna.gz](https://data.gtdb.ecogenomic.org/releases/release232/232.0/genomic_files_reps/ar53_ssu_reps_r232.fna.gz) |

GTDB publishes those two source files in its native format. A ready-made
DADA2 genus training file for R232 could not be verified. Supply one
locally formatted training FASTA covering both domains, for example
`gtdb_r232_toGenus_trainset.fa.gz`. This name is a local convention.
Renaming a native file does not convert it. Headers must contain
semicolon-separated ranks in order from domain through phylum, class,
order, family and genus. No species comparisons are made.

`taxonomy_databases.tsv` records the release inferred from each filename,
SHA-256 of the file as supplied, seed, inclusion and the fixed sequence
filter reference. Recognized older releases require `--include-candidates`.
Unknown filenames are local references whose release cannot be verified.
Preserve the original filenames for release detection. The lock includes
all supplied inputs. Replay reuses verified assignments.

#### Native assignments and database agreement

Sequence filtering still uses the existing root-level `taxonomy.tsv`
or `genus.fa[.gz]`. Adding files under `taxonomy/` never enables that
filter. `taxonomy_removals.tsv` counts the final features and reads each
database would remove under the organelle and extended rules for each
run and cutoff. This comparison cannot recover reads already removed
upstream. Reference coverage differs, including SILVA's limited coverage
of eukaryotes in the maintained training set.

The unit of classification is a unique full native sequence with positive
final counts in retained samples of a finished main pipeline. The union
is classified once per database with single-threaded
`dada2::assignTaxonomy`, seed from `--seed` (default 42), minimum bootstrap
zero and bootstrap output enabled. Shared-window IDs, halves, matched-only
runs, controls and stress runs do not enlarge the union.
`taxonomy_assignments.tsv` gives raw and thresholded lineages, all six
bootstrap scores, genus and genus score. Both 50 and 80 use the same scores.
The standard is 50 for a median unique native length of at most 250 bases
and 80 above that. With one eligible file the standard also supplies the
existing genus selector unless a separate root-level genus map or FASTA
already supplies it. No eligible file gives a skip notice.

Within each dataset and rank, identical names always match. Different
names match when they cover the same nonempty set of sequences among
those classified in both databases. Use the 50 cutoff to establish this
mapping for both cutoffs, so a stricter threshold cannot hide a split.
Require direct support for inferred renames across databases. A rename
cannot combine two names that coexist in any one database.

For explicit aliases supply `taxonomy/synonyms.tsv` with columns
`database`, `name`, `canonical` and optionally `rank` (default `genus`).
Use the full database filename. The same within-database safeguard applies.
`taxonomy_pairs.tsv` classifies each sequence at each cutoff as the same
taxon, a rename, a split or combination, classified on only one side, or
unclassified on both. Only changed assignments and one-sided calls count
as reads assigned differently. Raw names remain in the assignments table.

#### Genus counts, variation and findings

`taxonomy_counts.tsv` gives positive counts per pipeline, sample, database
and cutoff. Depth includes unclassified reads and excludes lost reads.
`taxonomy_summary.tsv` gives coverage and the number of assigned taxa.
`taxonomy_changes.tsv` gives the percentage of reads whose reconciled
assignment changes for each pair within the same pipeline. Average
proportions equally over samples, then over pipelines within each workflow,
then over workflows. These are descriptive differences. Truth is unknown.

`genus_presence.tsv` gives coverage across databases at each cutoff and
the original names. `genus_variability.tsv` reports population variance of
relative abundance separately for each sample and genus. Weight workflows
equally, finished pipelines equally within workflow, databases equally and
both cutoffs equally. Split the variance of pipeline means into workflows
and within-workflow settings. Split the variance of taxonomy means into
database means and cutoff variation within database, including the
database-by-cutoff interaction. The remaining component is the variance
after subtracting both marginal means and adding the grand mean. It
measures pipeline-by-taxonomy interaction. These five components sum to
the total. Bars divide the average component variances by the average
total variance over samples. Zero variance has no percentage breakdown.
Family and phylum have parallel presence and variability files.

For a two-group study `genus_findings.tsv` records ALDEx3 at gamma 0.5
for every finished main pipeline, database and cutoff. Prefer explicit
`--case` and `--control`. Without these, use the group named case when
present, otherwise the second alphabetically minus the first. The report
prints the contrast. Repeated samples require matching pair IDs. The time
printed before fitting is a rough serial estimate based on the 300-feature
timings below. Actual time depends on table size and hardware. Agreement
requires BH q below 0.05 and the same sign in every required fit. Report
agreement across databases for each pipeline and cutoff, across pipelines
and databases at each cutoff, and across both cutoffs together. A missing
genus cannot establish agreement. Unavailable tests are recorded separately.
Without groups, no genus significance tests run.

The offline taxonomy section has a 20 MB JSON budget. Sequence lists move
to the assignments file first, followed by the least abundant display rows
if necessary. The complete TSVs and full-data summaries remain unchanged.

### Uncertainty of one feature

Workflow reports open on 97% clusters when available. Switch to exact
sequences, select the contrast or a sample, and search by feature ID.
The contrast opens on the most abundant feature whose intervals
exclude zero in some estimates and include it in others. Otherwise
PROBE prefers a feature estimated by at least two pipelines. The
abundance view opens on the selected sample's most abundant feature. **Back** and **Next** step
through one pipeline, all pipelines, shared error, the full range,
variance shares and a projection. Squares mark standard settings.
Each pipeline label gives the workflow and up to two changes from its
standard. Hover or focus the label for all settings and the run code.
In step 2, select a workflow and **Color by setting**. The values appear
in text alongside the markers. Other workflows stay gray.
If no finished main standard detects the feature, the first available
estimate is labeled accordingly. Extra comparison runs never enter.

- `effect_uncertainty.tsv` and `merged_effect_uncertainty.tsv` contain one
  row per feature and dataset with an ALDEx3 contrast. Coverage counts
  are given overall and by workflow. The full range extends from the
  lowest lower endpoint to the highest upper endpoint. A range excludes
  zero only if both ends are strictly on the same side of zero. This is
  different from counting intervals that individually exclude zero.
- Average each variance component within each represented workflow,
  then average workflows equally. Preprocessing is the population
  variance of workflow means plus the average within-workflow population
  variance of the adjusted effects. The total adds samples, counts, scale
  and preprocessing. Workflows and settings partition preprocessing and
  must not be added again. Percentages use this total as the denominator.
- Missing estimates make both the range and shares incomplete. The
  displayed numbers then describe only available estimates, with weights
  renormalized within and across represented workflows. The full-panel
  exclusion flag stays blank. Fewer than two estimates leave shares and
  the combined interval blank. Zero variance also leaves shares blank.
  The dataset medians use complete features with defined shares.
- The approximate combined interval is the weighted mean plus or minus
  1.96 times the square root of total variance. It describes the tested
  pipelines. It cannot identify error shared by all pipelines. The full
  range has at least 95% coverage only if at least one included pipeline
  has no error of its own and its interval has at least 95% coverage.
  Intervals are per feature, without adjustment for multiple testing.
- `abundance_uncertainty.tsv` and `merged_abundance_uncertainty.tsv`
  cover every feature and sample, including studies without groups.
  Each pipeline uses its assigned depth n and proportion p. Nondetection
  contributes zero. Read sampling uses the weighted mean of p(1 − p)/n.
  Each pipeline has a 95% Wilson interval. The calculation assumes
  independent reads and gives a minimum that excludes scale and
  biological variation. Abundance values in the files are proportions.
- The projection divides the sample and count components by the selected
  multiplier from 1 to 20, keeping scale, estimates and preprocessing
  fixed. Each endpoint's distance from its estimate scales by the square
  root of the new to original pipeline variance ratio. In abundance mode
  the multiplier applies to depth. At p = 0 or 1, the plug-in variance is
  zero, so the display uses the limiting width factor 1/√multiplier.
  `sample_multiplier` is (samples + counts) / preprocessing. The analogous
  `depth_multiplier` uses read sampling. Both are blank for zero
  preprocessing. These are projections, not power calculations.

#### Shared shift in log2 effects

For each dataset and resolution, use features with estimates in every
finished main pipeline. Center each feature on its equal-workflow mean,
weighting pipelines equally within workflow. The shift of a pipeline is
the arithmetic mean of its centered effects over these features. With
fewer than ten shared features, the shift and adjusted variances are
blank. Step 5 gives the shared count and the reason.

- `effect_shift.tsv` and `merged_effect_shift.tsv` give the pipeline,
  workflow, settings, feature count in that pipeline's table (including
  detected features without a test), shift, shared feature count and
  `shift_share_pct`. The percentage is 100 times the weighted population
  variance of shifts divided by the mean preprocessing variance of the
  shared features. It is undefined if that denominator is zero. The
  workflow table shows the mean shift of its finished main pipelines.
- Subtract each pipeline's shift from its available effects. Append
  `var_preprocessing_after_shift`, `var_workflows_after_shift` and
  `var_settings_after_shift` to both effect uncertainty tables. The
  first is the sum of the other two. Incomplete features retain their
  original coverage and use their available pipelines. No estimate
  leaves these fields blank. The original ALDEx3 estimates, full ranges,
  variance shares and projections stay unchanged.
- A change in the feature set used by `clr.sm` can move effects together.
  Interpreting the entire common shift as a reference change is an
  assumption. The estimates alone cannot distinguish that explanation
  from other shared changes. The shift can overlap scale uncertainty
  and is not an additional variance component.

#### Offline preview limits

Compute summaries before selection. The abundance summary counts
features with at least one assigned read in every finished pipeline of
that sample. The denominator includes every feature in that sample's
uncertainty table. The complete TSV files retain all rows.

For effects, rank by mean estimated relative abundance across samples.
Keep the first 300 and then up to 200 more with mixed interval exclusion,
in abundance order. For abundance, keep up to 100 per sample. The exact
and merged uncertainty previews share 20 MB of uncompressed JSON.
Reduce features per sample first, then samples, then effect rows only
if still necessary. The feature and sample counts identify omissions.

The presence preview and each sequence resolution also have a 20 MB
budget. Presence retains the most abundant features and the full group
summaries. Sequence previews keep whole sample columns aligned across
resolutions, preserving the average over all samples. The report flags
omitted columns, oversized pairwise detail or an unavailable preview.
No omitted cell is interpreted as a nondetection.

A report-size check used 100 samples, 10,000 features and 96 pipelines
in six equally sized workflows. Counts were independent Poisson draws
with mean 0.12 (NumPy seed 777). Simulated effects and intervals exercised
the grouped view. Generating the inputs and one resolution of uncertainty
tables took 159 seconds and 702 MiB peak RSS. A separate process assembled
and rendered the report in 23 seconds at 2,114 MiB peak RSS. It reused the
same features for the 97% view to simulate no merges and supplied synthetic
diversity and agreement data. The 18.07 MB standalone HTML retained all
100 uncertainty samples, 500 effects per resolution and three complete
sample columns in the sequence matrix. These timings cover the preview
and table calculations only. They exclude preprocessing, clustering and
ALDEx3 fitting.

### Which pipelines find each feature

Count a feature once per finished main pipeline when it has at least one
read in any retained sample. Exclude `Lost` and `Unassigned`. Each dataset
uses its own comparison panel, with or without groups. Split halves, LULU,
stress runs and comparison-only runs never enter main detection counts.

The report opens on the 97% view when available. OTU methods group similar
sequences on purpose. The exact view can therefore show more differences.
Switch resolution to search, sort or filter features by group, by workflow
or by detection in one workflow but not another. Select a row for the
setting changes, read destinations and any finding. The summary selector
changes the group totals and paired bars. The feature table always shows
the main pipelines.

Each file below has a `merged_` counterpart when the 97% view is available.
PROBE applies the same detection rule **after** adding counts within each
cluster. It does not infer cluster membership from names.

- `feature_presence.tsv` gives one row per detected feature. Each workflow
  has found and finished counts and a standard-setting status. Separate
  columns count failed, unrun and noncomparable pipelines. A workflow with
  no comparable runs is absent from both lists of workflow names.
  `samples_found` counts distinct samples. `mean_reads_when_found` averages
  pipeline totals over detecting pipelines only. `mean_relative_abundance`
  is a proportion averaged across samples and configurations within each
  workflow, then equally across workflows, including zeros. The finding
  uses the existing conclusion for that resolution. Without a requested
  contrast the grouped result says “not tested”.
- `feature_presence_by_sample.tsv` gives the same detection denominators
  separately for every sample and feature, including zero detections.
- `presence_summary.tsv` gives separate partitions by group and by exact
  workflow combination. In order, the groups are one pipeline only, every
  pipeline, one workflow only, every workflow but not every setting, and
  some workflows. With one workflow, distinguish every pipeline, one
  pipeline only and some settings. A single finished pipeline counts as
  every pipeline. Read shares sum to 100% within each partition using the
  workflow-equal abundances of features detected in that view.
- `workflow_pairs.tsv` counts detections in both workflows and each alone.
  Shares use the full view as the denominator. Features in neither workflow
  do not contribute to that pair.
- `settings_presence.tsv` compares finished runs differing at one setting.
  Report the share of newly detected features in the changed run and the
  share of disappearing features in the starting run. For each disappearance,
  `read_fates.tsv` supplies removals and destination IDs when available.
  A reverse arrow in the read history traces the reverse comparison.
  Untraceable reads stay labeled “not traceable”.

The summary and pair tables use `any` for finished main pipelines and
`standard` for one finished standard per workflow. Dedicated standard and
one-change runs can supply these specific comparisons. For imports declare
`comparison=standard` or `baseline=true`. A workflow with just one supplied
pipeline uses that pipeline. Multiple unmarked configurations have no
known standard. An unavailable standard is never replaced by a surviving
alternative. For older grids without comparison labels, report all pairs
that differ at exactly one setting.

Test with made-up counts: workflow A gives 100 and 110, workflow B gives 60 and
50. The mean is 80, the within part 25, the between part 625 and the sum 650.

---

## Part 4. Targeted question, kept separate

Run `probe merge-order comparison --inputs reads -o merge-check` with a
verified paired FASTQ report containing a finished standard DADA2 pipeline
and the original, unchanged inputs. Choose a new destination outside both
folders. The original saved DADA2 result is the merge-after comparison.

Use the same primer handling and DADA2 paired filtering. Reuse the swap
diagnostic to merge filtered pairs with VSEARCH (minimum overlap 10,
maximum differences 10), infer sequences from the merged reads within
each sequencing run, then screen chimeras across runs and apply the
standard cleanup. Project both results onto the report’s shared region.
This compares two procedures. The merger and quality model also differ,
so the result does not isolate the effect of order alone.

`merge_order.tsv` lists retained counts, feature counts, unique features
and the percentage of composition moved per sample (half the sum of
absolute differences in proportions, times 100). Zero retained depth
leaves this percentage unavailable. `merge_order_counts.tsv` records
both counts and the signed change per feature, before minus after.
`context.json` records the reference run, settings and comparison window.

Save it in its own folder with its own table. It never enters the plan, means, SDs
or findings of the main comparison.

Test: running it leaves every main output file unchanged.
