# Which preprocessing steps move the final counts?

Use the workbench demo for a nested workflow comparison. For the separate step-level pilot on two synthetic communities, run

~~~sh
probe sensitivity --demo -o review
probe verify review
probe replay review -o repeat
~~~

Open `review/report.html` offline. The first chart ranks final relative abundance. Click a bar to inspect the tested settings, background range and features. Switch to depth, number of features present or feature counts. Compare the intermediate and final views to see whether downstream processing attenuated a change. Inspect empty samples, missing controls and omissions before interpreting ranks. The [matrix benchmark](benchmark.md) still provides paired tests, detection and profile distances for named pipelines.

Use sample IDs and workflow names without leading or trailing spaces. In wide TSV matrices, sample names that collide with metadata columns (`dataset`, `feature`, `genus`, `run`) get a `sample:` prefix, repeated if necessary to keep the headers unique. The original sample IDs remain in long tables and BIOM exports. Imported workflow names cannot be `All`, `workflows_not`, `mean_reads_when`, `pipelines`, `samples` or `workflows`. PROBE reserves the dataset suffix ` · genus` for its genus comparison.

## Compare complete workflows

Use `sensitivity --workflows` for demultiplexed, consistently oriented Phred+33 amplicons in a dedicated folder. Supply the longest expected **primer-free** insert, including biological length variation, for paired reads. Replace 260 below with your assay's upper bound. Omit the length for single-end reads.

~~~sh
probe sensitivity --workflows --inputs reads --amplicon-length 260 --plan-only -o review
probe sensitivity --workflows --inputs reads --amplicon-length 260 --baseline-only -o baselines
probe sensitivity --workflows --inputs reads --amplicon-length 260 -o comparison
probe verify comparison
~~~

Planning checks mate IDs and quality. Put the observed 5′ primer sequences in `primers.tsv`, one `primer` per mate in order. Cutadapt runs during planning if that file exists. The standard requires both anchored primers at error rate 0.1. An alternative keeps reads with missing primers. Without this file PROBE assumes primer-free input. Use `--length-range MIN:MAX` to compare an inclusive merged-length screen with no additional screen.

For paired reads, `--amplicon-length` is the longest expected insert including biological variation. PROBE first tries the usual DADA2 cuts with 20 bases of expected overlap. If none fit, it extends the higher-quality mate first, up to the median read length for each mate. If the median lengths allow only 12–19 bases of overlap, PROBE uses both median lengths and records a warning in the report and `sampling.tsv`. Below 12 bases, planning stops and reports the shortfall. For single reads use `--only` to omit mothur and Deblur and omit the insert length.

Inspect `workflow_levels.tsv`, `quality_bins.tsv` and `design.tsv`. The [Part 1 catalog](PROBE-plan.md#part-1-settings-for-every-step-and-workflow) lists the choices. The `source_type` column distinguishes sourced settings, PROBE rules and outstanding source checks. The URL is separate. Copy `workflows.tsv` to the input folder to narrow main levels within the catalog. A blank source, an unknown value or promotion of a candidate is rejected. The [workflow plan](PROBE-plan.md#part-2-which-pipelines-to-run) draws up to 16 balanced configurations per workflow using `--seed`. Only these mixed runs enter the means and SDs. Each workflow has equal weight. The standard and each one-setting change supply matched effects. PROBE runs any overlap once. Read `workflow_plan.tsv` for counts and estimates, `coverage.tsv` for comparisons and `requirements.tsv` for missing dependencies. `--baseline-only` uses just the first retained main choice per step without splits. `--include-candidates` tests each candidate separately on that baseline with role `stress`. No candidates enter the primary estimates.

The planner chooses the smallest maximum pairwise Cramér’s V from 500 balanced draws for incomplete products. Check `max_cramers_v` in `workflow_plan.tsv`. A low value limits pairwise associations but does not guarantee that all interactions can be estimated.

**PROBE rule.** First exclude any full pipeline losing more than half the samples. Remove samples with zero assigned counts in any other full pipeline from the comparison across all workflows. Check `comparison_exclusions.tsv` for names, counts and affected pipelines. Original outputs remain in `native_counts.tsv`.

### What runs

Paired FASTQ comparisons include all six workflows unless restricted with `--only`. The terminal lists the selection and progress. Use `--dataset-name NAME` and match it in metadata. The default name is Reads. The older step-level pilot and imported designs remain separate. Before a native run, PROBE checks executables, R packages and required files. Planning alone does not install or run the workflows.

* **DADA2** requires Rscript and Bioconductor dada2. The quality cut uses the median across libraries of the first 10-base bin below Q25 starting at or beyond base 50, or median read length minus ten when no such bin exists. Cap the quality cut at typical read length minus ten. Shift both mates by 20 bases where feasible, using 40 shorter if 20 longer is infeasible. Samples with zero filtered reads retain zero counts. `sequencing_runs.tsv` maps every `sample` to a `sequencing_run`. Otherwise one run is assumed. Learn errors and infer separately per run, then combine tables before removing chimeras. Two to five distinct Phred scores within a run and mate trigger the binned error model when installed. This heuristic does not prove binning. Inspect the recorded scores. If dereplication leaves too few adjacent bins for interpolation, PROBE records the use of the standard estimator in `dada2_model_warnings.tsv`. Independent and pseudo pooling use consensus chimera removal. Pooled inference uses pooled removal.
* **UNOISE and OTU** use VSEARCH to merge, filter, discover centroids from pooled abundances, screen chimeras and recruit reads by exhaustive best hit. Without a reference, only the de novo screen runs. The optional second chimera screen requires a local `chimera.fa` FASTA, as does Swarm's reference screen. The standard uses de novo screening only.
* **Swarm** requires Swarm and VSEARCH. Both support choices retain the seed quality screen. The standard also requires at least three reads or two samples.
* **mothur** requires mothur, VSEARCH, `alignment.fasta.gz` and one row in `mothur.tsv` with `start`, `end` and `max_length`. To distinguish the nominal amplicon length from the upper bound, supply `amplicon_length` in this row. Otherwise the command-line length is used. Pre-clustering differences equal the length divided by 100, rounded down with a minimum of one. The mandatory length limit applies even without an optional range. Taxonomic exclusions occur only in shared cleanup.
* **Deblur** requires VSEARCH, QIIME 2 with quality-filter and Deblur, and the BIOM CLI. Merged reads enter q-score and denoise-16S. The trim length is determined before q-score, then reused for the two halves. See `deblur_lengths.tsv`. The common sequence view sums identical prefixes at the shortest main Deblur length. The 97% view uses those coordinates. The genus view uses native sequences. `full_length_counts.tsv` marks Deblur as “different length”. `--deblur-forward` adds a separate forward-only comparison outside the main results.

The shared steps below reuse `before_cleanup.tsv` counts. `cleanup_parents.tsv` links each configuration to the native run. `native_counts.tsv` retains the resulting counts before prefix matching.

1. Supply `taxonomy.tsv` with native `feature` sequences and semicolon-separated `lineage`, or a DADA2 training reference `genus.fa` or `genus.fa.gz`. Archaea remain unless `--remove-archaea` is requested. A genus-only `genus.tsv` map does not supply a lineage.
2. Supply `negatives.tsv` with a `sample` column to enable the R package decontam's prevalence method. Controls are saved separately in `negative_counts.tsv` and excluded from biological summaries and findings.
3. Use `--index-design unique-dual`, `combinatorial` or `single` to compare no correction with UNCROSS2 per sequencing run. PROBE uses [Edgar's score as documented in tidypq](https://adrientaudiere.r-universe.dev/tidypq/doc/manual.html#uncross2_pq), with exponent 1 and cutoff 0.1. The expected leakage for a sequence is its run abundance times the selected rate divided by the number of samples in that run.
4. LULU runs once per workflow on the standard counts as a separate comparison. See `lulu_comparison.tsv`. LULU requires VSEARCH and the R package lulu. Missing dependencies skip only that comparison. Below 10 samples PROBE flags limited evidence for cross-sample patterns.

### How to read the figure

**All samples at a glance** starts with the 20 sequences with the highest average estimated relative abundance across samples, counting undetected cells as zero. Choose 50 or 100 rows, search all sequences, or rank by the largest SD in any sample. Switching to counts ranks by mean count. The SD scale spans zero to the largest SD on display. SD / mean uses a fixed 0–100% scale and saturates above 100%. Gray means no pipeline reported the sequence in that sample. An asterisk marks a split across workflows. Hover for the underlying numbers, or tap a cell to open its sample. Above 30 samples, numbers move into the tooltip. The SVG includes the selected rows and all sample columns.

The full matrices are `count_mean.tsv`, `count_sd.tsv`, `relative_mean.tsv` and `relative_sd.tsv`. The 97% view adds the same filenames prefixed with `merged_`. Values come directly from the corresponding cell variability table. The first column identifies the sequence, followed by original sample IDs. Multi-dataset files add a leading dataset column. An empty field means the sample belongs to a different dataset. Zeroes remain in these files. The sample detail table omits sequences undetected in that sample. “Found by” counts workflows with a positive mean in the selected view.

**One sample in detail.** PROBE keeps the original FASTQ or count-table IDs. Add an optional `names.tsv` or `names.csv` beside the inputs with columns `sample` and `label`, one row per ID you want to label. For example, `S1,North inlet` displays as “North inlet (S1)”. Unlisted IDs appear unchanged. Labels appear in the offline report and figure tooltips, so choose labels suitable for anyone who will receive those files.

The plot shows up to 15 sequences ranked by mean estimated relative abundance. Each dark tick is the overall mean, the horizontal bar spans one SD on either side, and the colored markers show workflow means. An SD bar can extend below zero. It describes spread, not a range of possible counts. The table includes every sequence detected in the selected sample and both measures. The measure selector controls the plot, SD sort, SD / mean and variance shares. The 97% selector changes the sequence and sample tables together.

**How these numbers are calculated.** For one sample and sequence at a time, average over finished main pipelines within each workflow, then give each workflow equal weight. A missing sequence contributes zero. Divide each count by that pipeline’s assigned depth before averaging relative abundances. The population variance is the weighted average squared deviation from the overall mean. It equals the variance of the workflow means plus the average of the within-workflow variances. Divide each part by the variance for its percentage. SD here is the spread across pipelines. It is not a standard error. Zero variance leaves shares blank, and a zero mean leaves SD / mean blank.

* `cell_variability.tsv` and `merged_cell_variability.tsv` contain the count and relative mean, variance, SD, SD / mean, minimum, maximum, workflow and settings percentages, and workflow means keyed by name as JSON. Relative values are proportions in the TSV. The report displays percentages.
* `sample_depth.tsv` and `merged_sample_depth.tsv` give mean, SD and range for assigned reads across those same pipelines. FASTQ input depth is shown separately. Merged files require the 97% comparison.

**The whole sample in one number.** Hover over a dot for the sample or pair. The **Your samples** section uses the existing `effect_points.tsv` or `merged_effect_points.tsv` rows. Highlighting compares the unrounded workflow change with the smallest available pair difference. If pairs are missing, the closest comparison only covers saved pairs. Only one of any tied closest matches is named. Up to 30 samples, read the heatmap by row and column. For larger studies, search the table by either name or ID.

Use `--block-name well` (or `site`, `patient`, etc.) to name the sampling unit in the report. Enter the singular form. With grouping, the default is “sampling unit”. Ungrouped studies say “samples”. This changes only the wording. The assignments still come from `blocks.tsv`. The figure describes how many of every 100 reads would have to move for two results to match.

PROBE starts with the study design and sampling depth. Only finished main pipelines contribute. Failed, empty and stress runs remain available in **Supporting detail**, along with the variance shares, read-sampling variation estimated from split halves, and pipeline inventory. Use **Copy results**, **Copy legend** and **Download figure** to reuse the study-specific text and SVG offline.

* **a. Size of the effect.** Estimated relative abundance differences equal half the sum of absolute differences in proportions, expressed as a percentage. Each sample comparison uses the same pipeline on both sides, averaged over configurations within workflows and then over workflows. When supplied, blocks identify independent units. Means give equal weight to represented blocks or block pairs and then to sample pairs within each. Without blocks, the report compares samples across supplied groups, or all sample pairs without groups. A group label alone does not establish independence. For each sample, compare every finished pipeline in one workflow with every finished pipeline in the other. Average the distances within each workflow pair, then give each workflow pair equal weight. The distance between mean profiles in `workflow_distances.tsv` remains a separate diagnostic. It can be smaller because opposing shifts cancel. Within-workflow distances average distinct configuration pairs within each eligible workflow. The separate-reads estimate is the mean split-half distance divided by √2. It is approximate and can be too high. Unsupported comparisons are omitted.
* **b. Cause.** Each point averages comparisons on one sample where only the named setting differs. Bars weight blocks equally and samples equally within a block. The underlying observations are in `effect_points.tsv`. These descriptive comparisons apply to the samples and settings tested. Pipelines are chosen configurations, not random replicates.
* **c. Sequences affected.** The three categories partition assigned reads using the existing `taxon_sources.tsv` variances. Positive pipeline variance at least as large as sample variance takes precedence. Otherwise, separate sequences found by every pipeline from those not reported separately in some pipelines. Invariant sequences remain with the stable group. Read shares use weighted mean proportions. Display rounding preserves 100% per bar.

With an ALDEx3 contrast, the next section counts findings retained in direction and significance across finished pipelines, findings in some or none, reversals and incomplete tests. With no contrast the design states why findings were not tested. The limits describe sampling depth, units and untested settings. None of these comparisons establishes accuracy.

### Exact sequences and 97% clusters

A 97% group centre needs at least two reads across samples in one finished main pipeline. Seeing the same single read in several pipelines does not qualify it. With VSEARCH available, PROBE orders eligible sequences by pooled abundance across finished main pipelines with deterministic ties. It builds centroids at 97% identity and assigns all sequences, including singletons, to their best matching centre. The exhaustive search uses identity definition 1, forward orientation, masking off and unlimited accepts and rejects. Full runs and complementary controls use the same fixed centroid panel. An unmatched sequence keeps its own group. In `merged_map.tsv`, `max_pipeline_reads` records the largest count in one main pipeline. A centroid cluster need not have every pair of members at 97% identity.

Native studies use the shared window. Imports can provide equal-length unambiguous DNA feature IDs or a `shared_regions.tsv` file with `dataset`, `feature` and `sequence` on a common forward window (at least 34 bases). Named features without sequences and studies without VSEARCH retain the original view. Genus summaries remain separate.

Use `merged_map.tsv`, `merged_counts.tsv`, `merged_workflow_shares.tsv` (including matched differences and split variance), `merged_effect_points.tsv`, `merged_taxon_sources.tsv` and `merged_headlines.tsv` alongside the originals. Available ALDEx3 results are refitted on cluster counts. `merged_missing.tsv` labels every missing main sequence by pipeline. “Merged into X” means a member X of the same cluster was reported. This is a possible explanation, not a read trace. “Not found” means no member was reported by that pipeline. Neither status establishes absence from the sample. Merging can obscure differences between close relatives. Optional [manual checks](../validation/README.md) can supply workflow-specific calibration warnings.

### Full-length matches and genus labels

When a finished workflow omits a feature with mean relative abundance of at least 0.1%, PROBE compares its most abundant full-length variant with every native sequence reported by that workflow. A global alignment counts each substitution, insertion or deletion as one difference. Identity is one minus the minimum number of differences divided by the longer length. This comparison requires native DNA sequences.

The Cause column and `feature_presence.tsv` describe the closest match. “Probably counted with” means that the match meets the clustering cutoff of a reporting OTU or mothur pipeline. It cannot establish where individual reads went. Below 97% identity the report says “no close relative reported”. The full sequences, closest ID, percent identity and number of differences are in `feature_matches.tsv` and its `merged_` counterpart when matches are available. Direct read tracking remains in `read_fates.tsv`.

When genus assignments are available, each shared-region code uses the genus of its most abundant native variant. Ties use sequence order. The first eligible reference by filename supplies the label at the dataset’s standard bootstrap cutoff. A missing genus appears as “Unclassified”. Tables with shared-region IDs retain their original codes and include a separate `genus` column.

### Reading the split

The target is the **finite set of successful main configurations**. It coincides with the declared grid only when every main run succeeds. Workflows are equally weighted, then configurations within each workflow are equally weighted. For each sample, between-workflow variance measures spread of workflow means about their equally weighted center. Within-workflow variance averages each workflow's mean squared distance from its own center. The two add to total variance. For vector outcomes, sum over feature coordinates. Average samples within biological blocks, giving each block equal weight. Each setting's contribution within its own complete grid is the variance of its level means. The remainder contains interactions. Within percentages use that workflow's denominator. Zero total variation has no percentage split. These are descriptive quantities without confidence intervals or a sampling-noise correction. A high share can accompany a tiny difference. Compare `workflow_distances.tsv` for absolute count differences and composition redistributed between mean profiles.

With ALDEx3 the findings panel covers features significant in any main run. It distinguishes significant, nonsignificant and undetected states. A missing test on that panel prevents its split. `conclusions.tsv` separately checks whether direction and adjusted significance persist across all finished main runs. A failed or empty configuration is excluded individually. A workflow with one survivor contributes its mean but has no within-workflow variation. A workflow with no survivors contributes no shares. With only one surviving workflow, interpret its setting shares only.

When surviving configurations no longer form a complete grid, PROBE uses the joint analysis’s symmetric orthogonalization of observed setting contrasts. It sums method and parameter contributions for each setting and reports the unexplained remainder as Residual. The split is descriptive and depends on the surviving runs. Systematic failures can bias it. If settings cannot be separated, the workflow variance is Unresolved. No missing result is imputed. Matched changes still require actual pairs. Imported complete grids need a control pair for each surviving configuration to estimate setting-specific noise. Inspect `run_status.tsv` and keep the failed rows. Review stress results separately in the count tables.

### Diagnostics and comparisons by genus

* Each workflow uses one pair of complementary, seeded splits at its standard settings. See `standard_splits.tsv` for the two depths and estimated sampling difference by sample. The same pair informs the split SD for that workflow. No per-setting noise share is inferred. Use `--no-workflow-splits` to skip controls. Imported controls use `half1` and `half2` roles with the same workflow and configuration as their main run.
* Split noise partitions the variation in differences between halves. Counts and depth use the difference in half counts. Composition uses half the difference in proportions. These are full-depth approximations under inverse-depth sampling variance, independent fragments and locally stable preprocessing. Richness, zeros, detection and ALDEx3 finding states use half-depth diagnostics. Thresholds, pooled denoising and nonlinear steps can violate scaling assumptions. Missing controls suppress noise for the affected workflow and overall estimate. Complete workflows retain their own noise checks. No noise is subtracted.
* `workflow_omissions.tsv` recomputes shares after removing each setting level in turn. Distinguish losing the winner by design from changes in ranking among settings that still vary. `workflow_shares.tsv` reports the mean size of matched changes. Counts sum absolute differences, so a reassignment can count twice. Composition is half the sum of absolute differences in proportions, as a percentage. Detection and findings count changed states. Other outcomes use absolute differences. These matching diagnostics are separate from variance shares.
* `read_fates.tsv` compares fragment positions in matched settings. A reassignment has a mapped destination. Removal means there was no retained assignment, without claiming a specific cause. Unclassified destinations are separate. Count-only imports cannot identify read destinations and report unknown. The report links them by run ID to the settings. Original FASTQ files remain untouched.
* To compare genus and sequence results together, add **one** of `genus.tsv` (unique native `feature` and `genus` columns), `genus.fa.gz` or `genus.fa` (a DADA2 training FASTA with genus labels) in the input directory. The FASTA option requires local DADA2 and uses minimum bootstrap support 50. Classify native sequences before shared-window projection. Switch datasets in the same report to the genus view. Inspect `genus_map.tsv`, `genus_counts.tsv`, `genus_coverage.tsv` and `genus_status.tsv`. Unclassified reads remain recorded and are excluded from named-genus proportions. A difference between views can reflect aggregation, classifier coverage or changed assignments. It cannot isolate a labeling effect on its own. Without a reference only the primary view is computed.
* [DADA2 can resolve a classification tie randomly](https://github.com/benjjneb/dada2/blob/master/src/taxonomy.cpp). Replay verifies and reuses the original genus map while rerunning preprocessing and checking analytical tables. Use `probe replay comparison --inputs reads -o repeated` with the original input files, including the training reference. To freeze assignments for a new comparison of the same features, supply the saved `genus_map.tsv` as `genus.tsv` in place of the FASTA. Unmapped features remain unassigned.

### Sample and feature diagnostics

Search the report for a feature. The preview stores at most 5,000 sample rows per dataset and displays up to 100 at a time. Full tables live alongside the HTML. The following exports use finished main runs only unless indicated.

* `cell_variability.tsv` counts detection in k of K runs. Agreement is the fraction of unordered run pairs that agree on presence or absence. A feature missing across all samples in a run is marked `not_represented`. A zero within a represented feature is `observed_zero`. These categories describe the table and cannot prove biological absence. The count and relative-abundance minima and maxima (`count_min`, `count_max`, `relative_min`, `relative_max`) include zeros over all finished main runs. Relative abundance divides the observed count by the assigned feature total in each sample and run, excluding lost and unassigned reads. TSV values are proportions and HTML shows percentages.
* For each sample, `cell_reference.tsv` lists features positive across all finished main runs and both halves of each supported configuration. If split controls are absent or no shared feature survives both halves, only full-data spread can be estimated using the full-run intersection. A warning flags fewer than ten reference features. Including a taxon in its own geometric mean can attenuate the spread. If that taxon alone varies, a reference of size K multiplies its log SD by (K−1)/K. Ten is a reporting heuristic. Divide each positive count by that fixed set’s geometric mean, then take log base two. On the reference set this is a CLR. Other features use a log ratio conditional on detection. No pseudocount is added. An empty reference, a sole reference divided by itself or fewer than two magnitudes leaves SD unavailable. Min, max and unscaled median absolute deviation describe the available values.
* `cell_components.tsv` decomposes squared log-ratio SD. Workflows with usable values receive equal weight, then each usable configuration within a workflow receives equal weight. The between term is the population variance of workflow means. Main effects plus interactions within each workflow are scaled by its workflow weight. Each cell share uses total variance as denominator. Unbalanced grids use symmetric orthogonalization when identifiable. The result depends on which levels remain after dropout.
* Split SD takes the square root of the weighted mean squared half-difference divided by four, using the same shared reference as processing SD. A reference taxon lost in one half drops out of both centers. If the focal taxon itself disappears from a required half, the ratio for that cell stays blank. `usable_splits` reports the number of usable pairs. Missing controls and zero split SD suppress the SD ratio. This inverse-depth approximation can fail after nonlinear denoising or rare-feature loss. It is a diagnostic, with no calibrated uncertainty interval.
* `matching_audit.tsv` measures features and read mass shared by all configurations. The 97% audit uses a deterministic greedy union panel in lexicographic sequence order, with ungapped Hamming distance at most 3% on the same forward window. Inspect `matching_map.tsv`. Indels and inconsistent orientation invalidate this comparison. Genus requires a supplied map or training reference. The 97% audit leaves the main counts unchanged.
* `specifications.tsv` sorts usable ALDEx3 effects with BH-adjusted p-values by feature. Join on run to recover settings. `effect_bounds.tsv` gives the minimum and maximum and the two endpoint runs, with tested and finished denominators. This envelope is conditional on the available tests and selected settings. It carries no confidence or causal guarantee.
* See [validation](validation.md) for the mock manifest and replay checks. `count_hashes.tsv` includes canonical SHA-256 fingerprints over nonzero final entries including loss categories, before and after shared-window projection. A pre-mapped import omits the native digest when the original per-run matrix is unavailable. The lock also covers the complete original file.

### Inspecting or importing results

* `native_counts.tsv` retains unprojected final counts and original feature IDs. `counts.tsv` uses the common coordinates. Both are sparse. An omitted feature in a completed sample is zero. The original FASTQ stays at its hashed input path. Intermediate tool scratch files are temporary.
* Native runs use the shared forward window, assuming a common start and orientation. Different variants may collapse, and OTU centroids can differ from ASV labels. This comparison cannot prove biological equivalence. Use an explicit `feature_map.tsv` on import to compare a common taxonomy instead. Inspect `shared_regions.tsv`, `step_reads.tsv`, `sample_metrics.tsv` and `taxon_profiles.tsv`.
* Supply `design.tsv` with run, dataset, workflow, configuration and reason. Use JSON like `{"pool":["DADA2","pseudo"]}` or `{"identity":["OTU","0.97"]}`. Keys must match within each workflow only. Roles are `choice`, `stress`, `half1` and `half2`. Supply `counts.tsv` with run, sample, feature and count. Include all planned rows and a status for each failure. All primary runs must cover the same samples. Reuse the existing feature-map, group and block formats. Only compare like units and features.
* Planning scans the full input. Execution saves reusable intermediates in `stages/` and their hashes in `stages.tsv`. The cache can contain sequence data. Successful runs remove it unless you pass `--keep-stages`. Planning prints a rough working disk estimate. Intermediate disk use and memory scale with library size and the number of configurations. Keep original inputs, the run lock, all exported tables and their checksums for replay.

## Compare combinations of steps

Use the following command for a synthetic joint comparison with a budget of 60 estimation pipelines.

~~~sh
probe sensitivity --demo --joint --max-pipelines 60 -o grid
probe verify grid
~~~

Open `grid/report.html` offline. The example has two communities, six samples per community and two deliberately different reference panels. Switch the outcome from counts to **Detected features**, **Number of zeros** or **Which features were detected**. The last view can change even when the number of detections stays constant. The option chart shows average detections, zeros and assigned reads. The tables below it show matched losses, reference errors and whether omitting an option changes the leader.

### Choose a grid

~~~sh
probe sensitivity --inputs reads --joint --dada2 --steps trimming filtering denoising --max-pipelines 60 -o pilot
probe design --choices choices.tsv --joint --max-pipelines 360 -o plan
probe sensitivity --inputs completed-plan --joint -o review-grid
~~~

* Use `--joint` to vary the selected steps together. The existing mode compares one step at a time. The cap counts estimation pipelines per dataset and defaults to 360 (range 2–4096). With 360 combinations, the native experiment evaluates 360 full runs and 720 complementary half runs. Each input sample uses the same fragments and split across configurations. Caching can reuse upstream work. External tools, memory and time may limit practical grid size.
* If the compatible product fits, every combination is included. For larger products, a seeded random draw without replacement selects compatible configurations. Single-setting swaps reduce imbalance in each option’s frequency. The selection does not reward configurations for having neighbors. Constraints may prevent perfect balance. Inspect the pipeline counts by option. A new seed can change the ranking. Use `grid.tsv` for coverage and `pipeline_options.tsv` for the realized settings. The observed product counts combinations of observed levels before exclusions. A sparse draw can miss options or have no matched pairs. Raise the cap or narrow the grid in that case.
* After freezing the estimation sample, PROBE adds up to 20 compatible runs per dataset to improve one-step comparisons. Change the cap with `--matched-runs` (0–4096). Set it to 0 to run just the estimation grid and its controls. With `--max-pipelines 60 --matched-runs 20`, one sampled dataset needs at most 60 estimation runs, 120 split controls and 20 comparison runs. Exhaustive grids need no extras.
* In `design.tsv`, `choice` identifies an estimation pipeline and `matched` identifies a comparison-only full run with no halves. A matched run can be compared with any estimation pipeline differing at exactly one step. See `matched_pairs.tsv` for the actual pairs. Extras never enter share estimates, split estimates, resampling, option means, group warnings, interaction estimates or the feature universe. They can change the matched magnitudes alongside shares. The shared sequence window is fixed without them. Imported results must preserve roles and comparable feature coordinates.
* Supply `choices.tsv` in the FASTQ folder to define the levels. A step with one level stays fixed. Use `excludes` for incompatible IDs. When enabled, DADA2 and VSEARCH supply background denoisers and the joint denoising grid unless explicitly overridden. Without them, the native count threshold is labeled minimum count. DADA2 cannot use joined mates. Comparing DADA2 error-learning settings requires DADA2 inference.
* For external pipelines, keep the planner's `design.tsv` and `choices.tsv` with the resulting `counts.tsv`. A plan marked `step=joint` is recognized automatically. Hand-built designs can use `--joint` and a JSON object in each configuration field, e.g. `{"trimming":["truncate",140],"denoising":["DADA2","pooled"]}`. Use identical keys across pipelines, unique configurations per role, and identical sample IDs in all full runs. Each half must match its full configuration. Include an explicit zero row for any sample with no counts. Omit unavailable controls rather than fabricating them. Import final counts with stable feature IDs or a feature map.

### Read the shares

For each biological sample, the target is variance over the observed estimation pipelines, summed over features for multivariate outcomes. Each pipeline has equal weight, so methods with more settings can receive more weight. Repeated samples within a block are averaged first, then independent blocks receive equal weight. The report partitions this observed variance for each outcome in `shares_*.tsv`.

* **Method** compares method averages within a step. **Parameter** measures setting differences within those methods. The largest step is ranked by their sum. Unvaried components are omitted.
* **Combination** is the remainder after fitting all additive effects. On a complete product it captures nonadditivity. On a subset the centered method indicators and within-method setting contrasts are symmetrically orthogonalized using the inverse square root of their Gram matrix on its nonzero eigenspace. This allocates overlap without ordering the steps. The resulting shares depend on coverage, and the remainder cannot isolate specific interactions. Rank-deficient grids receive no attribution. Saturated grids have no independent residual information.
* With positive variation, shares add to 100% before rounding. An invariant outcome has no percentage split. Missing estimates stay blank. `option_influence.tsv` shows the new leader after each omission and `leave_one_out_shares.tsv` gives the recomputed breakdowns. Removing the only alternative to the original leader fixes that step by design. Those rows are identified separately from competitive rank changes.
* **Noise** shows the variance of split differences under the same partition as a percentage of observed total variance. Counts and assigned depths double each half before differencing. The difference is divided by two for these and relative abundance, assuming roughly linear yields and independent half-depth errors at stable composition. For detection, richness, zeros and ALDEx3 outcomes the difference is divided by √2 and describes half-depth sensitivity only. Noise is displayed separately and can exceed 100%. A single split is noisy. Inspect low-depth flags and repeat at the target depth before acting.
* On incomplete grids with residual degrees of freedom, the analysis estimates chance allocation as the unadjusted residual variance divided by its degrees of freedom, multiplied by the rank of each component. Method rank is the number of methods minus one. Parameter rank is the number of options minus the number of methods. Each adjusted component is bounded below by zero. The removed variance returns to the remainder. This is a sensitivity correction under an exchangeable residual approximation. It cannot guarantee unbiased estimates when options are missing or interactions are structured. Full products and saturated grids retain raw shares. Compare `raw_share_pct` with `share_pct` and `chance_removed_pp`.
* **Sensitivity to these pipelines** shows the 2.5th and 97.5th percentiles of resampled shares. Treat these as descriptive ranges. They have no demonstrated coverage guarantee for the full grid. Each draw resamples biological units together across all estimation pipelines. On incomplete grids it also reweights the observed pipelines with Dirichlet(1,…,1) weights and refits the contrasts and adjustment. Untested combinations remain unobserved. To check representativeness, repeat with a new seed or increase the grid size.
* Read `sensitivity_low` and `sensitivity_high` in the share tables. Legacy confidence-limit fields stay blank for partial grids and selected findings. Ranges need six units, at least 20 usable draws and at least 90% usable resamples. The default is 500 draws. If storing unit matrices would exceed 128 MiB on an incomplete grid, the report withholds the range. Neither a high share nor a split comparison establishes a causal effect or greater accuracy.

### Inspect effect sizes and combinations

`interactions.tsv` compares complete two-by-two sets where all other options are identical. For each pair it reports the root mean square of the difference of differences (A1B1 − A1B2 − A2B1 + A2B2), summed in squared units over outcome coordinates before taking the root. The rows share pipelines and can include higher-order effects. They do not partition the remainder. Unmatched pairs are omitted. Treat an estimate from one matched set as exploratory.

The share table includes matched changes by component. Method comparisons cross methods and parameter comparisons stay within method. The columns show average assigned reads per nonempty sample, the percentage of input fragments assigned to two different features, total variation between assigned proportions as a percentage, and the count of features gaining or losing detection. They average matched comparisons, so the quantities can differ from the means across all runs. A blank indicates no evidence for that measure.

### Diagnose missing features and uneven losses

A detection is a positive assigned count. Zeros use the fixed union of features detected in any estimation pipeline within a dataset. Lost and unassigned reads are excluded. With that fixed denominator the variances of richness and zero count must agree. Empty libraries are visible in detection totals and prevent relative abundance partitioning. The matched zero comparison requires nonempty libraries on both sides.

The first view ranks component shares and shows the size of the change for the selected outcome. Counts compare average read retention when input totals are available, otherwise assigned reads. Relative abundance uses the mean percentage redistributed in matched comparisons (half the sum of absolute proportion differences, times 100). Findings compare mean significant taxa per tested estimation pipeline, including zero discoveries. The headline compares the most separated methods or two settings of the same method. These are descriptive option averages. Open **Details** for all options, uncertainty, warnings and diagnostics.

Use **Follow a taxon or feature** to search features significant in any estimation pipeline, features with a whole-group zero warning and up to 50 with the largest range in total counts across estimation pipelines. The offline page includes up to 24,000 feature-by-pipeline rows per dataset, prioritizing frequent significant results and flags. Other priority features remain searchable with summary counts. Read-fate totals for detailed profiles include all matched comparisons, with up to 300 examples per feature and 10,000 per dataset. Search `taxon_profiles.tsv` for every feature and pipeline and `read_fates.tsv` for all routes.

* Native joint comparisons follow sampled fragment positions through preprocessing, VSEARCH centroid maps and DADA2 filtered read identifiers, dereplication and inference maps. Counts are reconciled before reporting. `read_fates.tsv` traces each positive-to-zero comparison between nonempty libraries, including low counts. **Merged** indicates a mapped correction to another denoised sequence when denoising or error learning changed. **Reassigned** means another feature received the read without that evidence. **Removed** means it did not survive. **Unassigned** means it survived without a comparable label. An event with several fate types is mixed. Imported count tables alone have unknown fates. A feature label can reflect a sequence cluster, not a biological taxon. A fragment can occur in multiple comparisons.
* `zero_rates.tsv` uses ordered pipeline pairs differing at one step. Its denominator counts sample–feature comparisons with at least 10 counts under A. Its numerator counts those with zero under B. `processing_zeros.tsv` identifies samples and features. These are repeated comparisons, not independent observations. `feature_losses.tsv` reports mean count decreases, which can include reassignment.
* Provide `step_reads.tsv` for imported runs and `groups.tsv` for group summaries. Compare `sample_losses.tsv`, `group_losses.tsv` and `loss_gaps.tsv`. Loss is conditional on entering the stage. Zero input is excluded. Group gaps compare the highest and lowest mean loss in percentage points. Inspect group sizes, initial depth and pipeline coverage.
* Use `truth.tsv` with dataset, sample, feature and count for a mock community of known composition. `option_metrics.tsv` averages total variation distance (half the sum of absolute proportion differences) by option. `truth_changes.tsv` compares B minus A with all other choices matched. Negative means closer to truth. Incomplete spike-in profiles do not specify community composition. Compare the same known panel on both sides before using this metric.

### Compare taxonomic references

Place two or more versioned, tab-separated reference files in `reads/databases/`, each with columns `sequence` and `shared`. Use unique ACGT sequences within each file and harmonized labels at the same taxonomic rank. The filename stem identifies the database. Alternatively, include a `database` column in `reference.tsv`. The input manifest hashes the files.

~~~sh
probe sensitivity --inputs reads --joint --steps database classifier -o references
~~~

Native comparisons use exact matches or a unique label among forward-prefix matches, with the reverse end checked for joined reads. Ambiguous or missing assignments go to Unassigned. Use compatible primer coordinates. This is a small-panel check. For production classifiers or large curated databases, import counts from externally classified runs and map labels onto the same taxonomy. PROBE does not download or train those classifiers. Without taxonomic mapping the reported features are sequence groups, which need not correspond to distinct taxa.

### Which conclusions move?

Add `--case Yungay --control Baquedano` with the appropriate group labels and local ALDEx3. The [soil notebook](atacama.ipynb) includes a four-pipeline example. The default scale uncertainty is 0.5. ALDEx3 runs on full matrices and available halves. `shares_findings.tsv` covers only features with BH-adjusted p below 0.05 in at least one full estimation pipeline. Selection occurs once before resampling. Half runs, refits and extra matches cannot add features to this panel. This is a descriptive analysis conditional on selection. If no feature qualifies, the report explains why it omits the finding share. `shares_detection.tsv` and the feature explorer still cover the full detection union. A feature can be significant (BH-adjusted p below 0.05), not significant or not detected in that pipeline. Each state is encoded as a separate indicator scaled by 1/√2, giving every state change squared distance one. Significant sign reversals remain significant in this outcome. Inspect `finding_changes.tsv` for direction reversals, detection changes and split disagreements. A missing test for a detected feature on the selected panel prevents estimation of its finding share. Missing tests outside the panel do not block the result.

`shares_effects.tsv` covers only features with numerical log₂ effects in every full run. The split comparison requires the same panel in both halves. `finding_coverage.tsv` reports these denominators separately. `group_zeros.tsv` flags features absent from a whole group when that same group totals at least 10 reads for the feature in one other estimation pipeline. Counts can accumulate across samples within the group, never across pipelines. The supporting run and count are recorded. Inspect flagged discoveries in `pipeline_effects.tsv`. A zero group can contribute to a large effect. The flag alone cannot establish why the effect occurred.

For finding sensitivity ranges request `--finding-draws 200`. Each draw refits every eligible estimation pipeline on the same resampled pairs or samples within groups. With 60 pipelines this can add 12,000 ALDEx3 fits. An absent feature can contribute a nondetection to the finding outcome. Numerical effects still require the fixed common panel. Failed tests and zero total variation can prevent a range. Check the status for each measure in `finding_bootstrap.tsv`.

## Read the automatic method comparison

The report opens with the largest measured step that has multiple methods in every contributing background, when available. Each bar shows total variance and the percentages explained by differences between method averages and by changing settings within methods. These shares apply to that step and the tested settings. Different levels of filtering stringency can drive large differences. A large percentage can accompany very little total variation.

Select a step to see the following panels. The initial background has the most eligible samples for the selected measure. Change **Background** to inspect another matched configuration.

* **Compare methods and settings** groups all tested choices by method. Shaded rows average settings equally. Assigned, lost and unassigned are totals across samples. Features per sample is the arithmetic mean across samples. Totals include empty samples. Missing accounting stays blank in the exported tables. The within-method variance column uses the selected measure and matched sample weights.
* **Which samples changed?** automatically compares two method means, or two settings when only one method is available. Choose any two means or settings to see paired values and the signed difference B minus A. Switch between assigned counts, detected features, lost and unassigned counts. The horizontal axis adjusts to the displayed range. Sorting is by absolute difference. Repeated visits are separate rows, not independent replicates.
* **All settings by sample** compares every choice. The method gap is the maximum minus minimum of the per-sample method means. The last two columns are unweighted components for the selected variance measure. A missing proportion is distinct from an observed zero count.
* The feature panel separates across- and within-method contributions to count or composition variance. Background rows show how the result changes with the rest of the pipeline. Review failed runs and excluded samples before interpreting rankings.

Save the paired differences, method results or sample comparison directly from the offline report. The complete `method_results.tsv` contains one row per setting and one mean per method, background and stage. The complete `sample_sensitivity.tsv` contains each eligible sample's variance components and weight. Sum the weighted components within a background, then average across eligible backgrounds to reproduce the step totals. The JSON report previews up to 200 rows per summary table. Controls and incomplete choice panels are excluded from method averages. These breakdowns describe preprocessing sensitivity. They do not estimate biological variance or establish accuracy.

## Run on amplicon reads

~~~sh
probe sensitivity --inputs reads --backgrounds 2 -o pilot
probe sensitivity --inputs reads --backgrounds 10 --vsearch --dada2 -o extended
probe replay extended --inputs reads -o repeated
~~~

Use a dedicated folder of single-end or matched paired FASTQ files, e.g. `S1_R1.fastq.gz` and `S1_R2.fastq.gz`. Keep all outputs outside it. Each pair is one fragment. By default a seeded reservoir selects up to 5,000 fragments per sample without replacement. All input reads are scanned. Mates stay together. Change the cap with --reads-per-sample. The sampling table separates subsampling from later read loss. Memory still grows with retained reads, samples and features. For larger panels use the sparse import below. No external tools are needed for the default demo.

* The default varies tail trimming, quality filtering, read use for paired libraries and minimum exact-sequence count. These are simple baselines. A minimum count filter does not correct sequencing errors.
* `--vsearch` adds [VSEARCH](https://github.com/torognes/vsearch) UNOISE and OTU clustering. `--dada2` requires Rscript and [DADA2](https://benjjneb.github.io/dada2/tutorial.html) and adds pooled and independent inference. These options use local installations. They compare the complete adapter behavior including any internal filtering. For separate native paired processing and taxonomic rank selection, see `probe counts-16s --help`.
* Without a reference, PROBE compares a shared window of up to 200 forward bases. It assumes a common amplicon start and orientation. It compensates for known native fixed-front trims and stops before a joined mate. The start is the latest retained start. The end must be covered by at least 95% of counted reads in every nonempty sample, run and stage, including controls. The 200-base cap, 95% coverage and 50-base minimum are practical defaults, not biological thresholds. Short and ambiguous windows are Unassigned. If fewer than 50 shared bases remain, only depth is ranked. Individual matrices then retain their original features.

  The same window defines features for the analysis, ALDEx3 and exports. The SR identifiers refer to exact shared sequences. See `shared_regions.tsv` for one-based inclusive coordinates, `feature_map.tsv` for original identifiers and `sample_metrics.tsv` for retained and unassigned counts. Sequences identical in the window may differ elsewhere. A shared sequence cannot establish species identity. Do not combine loci, orientations or unknown offsets. Use externally aligned counts or a reference if the assumed common start is inappropriate.

* For a common target supply `reference.tsv` with columns `sequence shared` and optional `database`. Use small same-region ACGT references with comparable labels. The default accepts one unambiguous label matching the observed prefix and, for joined mates, suffix. Ambiguous and missing labels go to Unassigned. This is a matching diagnostic, not a trained classifier. For large reference collections import externally assigned features.
* To compare primer removal supply `primers.tsv` with column `primer` and one ACGT string per mate in observed orientation. Multiple named reference sets enable the database comparison. Supply `blocks.tsv` for repeated donors, using dataset name `Reads` for a FASTQ folder.

Try all ten pilot steps with the included primer and reference examples and both optional tools.

~~~sh
probe sensitivity --demo --vsearch --dada2 --backgrounds 2 --steps primers trimming filtering read_use errors denoising chimera database classifier offtarget -o all-steps
~~~

The extra contrasts cover fixed versus anchored primer removal, DADA2 error-learning input order, UCHIME versus no removal, two reference sets, exact versus prefix matching and a minimum-length screen. Length alone cannot establish off-target identity. The pilot randomizes the core background settings with a fixed seed, uses simple frequency filters outside the denoising sweep, and holds optional stages at baseline except when tested. The errors sweep fixes DADA2. Cached upstream results are reused within a background. The recorded configuration is authoritative. Changing the settings or their range changes the target of the comparison.

## Choose the FASTQ settings

Put a tab-separated `choices.tsv` in the FASTQ folder. PROBE reads it automatically. The schema matches the planner. This example uses the native runner.

~~~tsv
id	step	tool	setting	reason
t0	trimming	none	0	Untrimmed comparison
t1	trimming	fixed tail	10	Remove a fixed tail
t2	trimming	truncate	120	Compare fixed length
f1	filtering	expected errors	1	Stricter error budget
f2	filtering	expected errors	2	Looser error budget
~~~

A step with one level is fixed. Steps with multiple levels are swept unless you specify `--steps`. Unlisted steps retain their built-in background choices. To freeze those, include a single row for each. Optional `excludes` lists incompatible IDs separated by spaces. The runner validates available methods. Other native options include `fixed front`, `quality tail`, `mean quality`, `read_use` with `forward`, `overlap`, `exact overlap` or `join`, and `minimum_count` with `exact minimum`. Forward and join take setting 0. Overlap settings specify minimum overlap length. The legacy `denoising` step name still works.

The paired overlap baseline tests ungapped suffix and prefix overlaps from longest to shortest. It accepts up to 10% mismatches by default and chooses the higher-quality base at disagreements, with forward ties. Use `--max-mismatch-rate 0` for exact matching. Increased retention alone does not validate merge accuracy. For native paired DADA2 processing use `counts-16s`.

## Does my conclusion survive?

For a two-group contrast add `groups.tsv` with columns `dataset sample group` and optional `pair`. Use the value of `--dataset-name` (default `Reads`) in FASTQ mode. Provide all biological samples once and at least two independent units per group. Repeated pairs require one case and one control per pair. If you supply blocks, use the same pair IDs. Run in an R environment containing ALDEx3.

~~~sh
probe sensitivity --inputs completed --case treated --control baseline --da-draws 128 --gamma 0.5 -o conclusions
~~~

The optional analysis uses the existing ALDEx3 bridge, log2 case-minus-control effects, the specified scale uncertainty, HC3 tests and BH adjustment within each run. It uses final observed integer counts and excludes accounting rows. Joint runs also test halves separately as controls. Identical inputs reuse a fit. The report and `conclusions.tsv` count significant results out of finished main runs. Failed and empty runs are listed separately. Retaining a finding requires at least two finished runs, the same effect direction and BH-adjusted p below 0.05 in every finished run. This says nothing about failed runs. A taxon with no assigned counts in a finished run disappears in some pipelines. A detected taxon with no usable effect or adjusted p has incomplete evidence. The `not_detected` and `unavailable` columns record both situations even when a significant reversal is observed. Inspect `pipeline_effects.tsv` and `conclusion_runs.tsv` for details. The default scale uncertainty is 0.5. Set `--gamma 0` explicitly to omit scale uncertainty. “Direction reverses” requires a positive and a negative effect, each with BH-adjusted p below 0.05 in at least one pipeline. This is a sensitivity flag, not a formal test of the difference between pipelines. Pipeline runs reuse samples and are not independent replication. Interpret a taxon only when identifiers have been mapped to a comparable taxonomic level.

The decision guide reports how many backgrounds exceeded their own noise reference. A background fixes the other settings and changes just the step under review. For example, “6 of 10” means that spread was strictly greater than the reference in six backgrounds. It does not mean a 60% probability of a biological effect. These backgrounds reuse the same samples. The report also lists the samples and features that moved most.

Each background gets one comparison. Its reference is the larger of its split estimate and rerun estimate when both exist. A split estimate is required. Ties do not count as above. The denominator excludes incomplete comparisons, missing split controls and backgrounds with excluded samples. Richness has no full-depth verdict. Check `planned_backgrounds`, `assessed_backgrounds`, `above_backgrounds` and `low_depth_backgrounds` in `decisions.tsv`. The mean chart marker is descriptive and does not determine the count.

A sample with fewer than 50 assigned counts in either half flags its background for review. This is a screening threshold, not a validated minimum. Low-depth comparisons still count if otherwise assessable. Inspect `min_half_depth`, `low_half_depth` and `above_reference` in `backgrounds.tsv`. For example, a single shallow split can dominate an average even when most backgrounds exceed their own reference.

Half or more of all runs or choice runs with empty or failed results triggers a prominent warning.

## Import nf-core/ampliseq 3.2.0 results

The planner writes a Bash launcher and a table of commands for a local Nextflow installation. Provide a [samplesheet](https://nf-co.re/ampliseq/3.2.0/docs/usage) with unique sample names and absolute FASTQ paths. Use one sheet for full libraries, or pass the full sheet followed by two separately prepared complementary half sheets. To make halves automatically, pass one sheet and `--split-reads`. PROBE reads the local files twice and writes two complementary, seeded, balanced gzip FASTQ subsets and sheets inside the new plan folder. Mates stay together. Allow disk space for another compressed copy of the reads. Files use normalized FASTQ identifiers. Without halves no split estimate is reported. Use a fresh directory and keep sheets and reads in place.

~~~tsv
id	step	tool	setting	reason
a	filtering	DADA2	max_ee=1	Lower error limit
b	filtering	DADA2	max_ee=2	Higher error limit
~~~

For reads that already have primers removed, run

~~~sh
probe design --choices nf-choices.tsv --ampliseq samplesheet.tsv --already-trimmed --profile docker --backgrounds 1 -o plan
bash plan/run-ampliseq.sh
probe sensitivity --inputs plan -o reviewed
~~~

Otherwise replace `--already-trimmed` with `--primers FORWARD REVERSE` using your own primer sequences. Review commands and disk requirements before executing. The launcher uses separate work directories outside the plan. The generated commands accept DADA2 trimming settings `trunclenf`, `trunclenr`, `truncq`, filtering settings `max_ee`, `max_ee_r`, `min_len` and cutadapt primer settings `cutadapt_min_overlap` and `cutadapt_max_error_rate`. Multiple space-separated assignments can define a single level. The planner adds `--skip_taxonomy`. Additional [ampliseq settings](https://nf-co.re/ampliseq/3.2.0/parameters) include the following.

| Step | Tool | Settings |
| --- | --- | --- |
| denoising | DADA2 | `sample_inference=independent`, `pooled` or `pseudo` |
| read_use | DADA2 | `mergepairs_strategy=merge`, `concatenate` or `consensus` for paired reads |
| clustering | VSEARCH | `vsearch_cluster=false` or `vsearch_cluster=true vsearch_cluster_id=0.97` |

Clustered runs require `vsearch_cluster/ASV_post_clustering_filtered.table.tsv` and the matching `.fna` file. Missing cluster outputs fail that run. Unclustered runs use the DADA2 files. The importer matches identifiers from [dada2/ASV_table.tsv and ASV_seqs.fasta](https://nf-co.re/ampliseq/3.2.0/docs/output) by sequence for each results/R… directory. It does not infer taxa, lost reads or intermediate counts from the final ASV matrix. Generated commands require Nextflow, a working execution profile and the upstream dependencies. Testing covered generated commands and representative output files, not a live Nextflow deployment.

## Read a count matrix in R

Add `--export-run R000001` to the sensitivity command, using any valid run ID. The selected final counts are written to `matrix.biom` (BIOM 1.0 JSON) and `matrix.tsv`. Lost and Unassigned are excluded.

~~~r
x <- as.matrix(read.delim("review/matrix.tsv", row.names = 1, check.names = FALSE))
otu <- phyloseq::otu_table(x, taxa_are_rows = TRUE)
b <- biomformat::read_biom("review/matrix.biom")
~~~

## Design a larger experiment

~~~sh
probe design --assay bulk -o guide
probe design --assay bulk --choices choices.tsv --dataset StudyA -o plan
probe sensitivity --assay bulk --inputs completed -o comparison
~~~

Choose `amplicon`, `shotgun`, `bulk`, `singlecell` or `post`. Each guide lists candidate steps, tools, settings, checks and compatibility considerations in `steps.tsv`. These are design aids. Only the amplicon pilot above runs FASTQ directly in this command. The workflow catalog includes [ampliseq](https://nf-co.re/ampliseq/3.2.0) and [taxprofiler](https://nf-co.re/taxprofiler/2.0.1). The planner does not launch workflows or infer which external versions and settings work together.

Use one row per choice. Pick step names from the guide. Here is a minimal comma-delimited example, also accepted by the table reader.

~~~csv
id,step,tool,setting,reason
u,trimming,none,off,Untrimmed control
q1,trimming,fastp,Q15,Lower threshold
q2,trimming,fastp,Q20,Higher threshold
~~~

Optionally add `excludes` containing space-separated incompatible IDs. Combine inseparable operations into one step. Each background draws a compatible choice per step, then changes one step at a time. Review `skipped.tsv` when present. Execute the planned rows on the same inputs with your workflow. For controls, rerun the same configuration twice and process complementary random halves split within each sample, keeping mates together. Record failures. Copy the plan's `design.tsv` into a fresh input directory with the following tables.

| File | Columns and meaning |
| --- | --- |
| design.tsv | Required unique `run`, then `dataset background step tool setting`. Optional `role` defaults to choice. Controls use repeat1, repeat2, half1 and half2. Optional `configuration` is a JSON object keyed by step. Only the selected step can change in a sweep. |
| counts.tsv | Required sparse `run sample feature count`. Optional `stage` is immediate or final, default final. Include a zero row for an empty sample. Missing features within a reported sample count as zero. |
| feature_map.tsv | `run feature shared` for original IDs. Multiple IDs may aggregate. If a map is supplied, omitted features become Unassigned. Otherwise IDs must already match. Reserve Lost and Unassigned for accounting. |
| run_status.tsv | `run status reason`. Mark failures as failed. Missing final data also flags failure. Empty status is computed from the supplied counts. |
| step_reads.tsv | `run sample step reads_in reads_out` in consistent units. |
| blocks.tsv | `dataset sample block` for every sample if used. Block is the independent unit, e.g. donor. |
| cells.tsv | `run sample cell kept` with 0 or 1. Supply pseudobulk counts per biological sample separately. |
| truth.tsv | `dataset sample feature count` in the shared feature space. Enables total variation distance from a known profile. |

Specify one `units` value in design.tsv throughout a comparison, choosing counts, fragments, UMIs or estimated_counts. Analyse estimated profiles separately. The MetaPhlAn helper uses one terminal rank and labels abundance times reads processed as estimated counts. Signed transforms, percentages and mixed measurement units are unsuitable as observed counts. The post-processing guide includes tasks outside this count model.

## What the estimates mean

For each dataset, step, background, stage and sample, each tool receives equal weight. Settings within each tool share its weight equally. **Within** is the mean over tools of the mean squared distance of settings from their tool mean. **Across** is the mean squared distance of tool means from their grand mean. Their sum is the exact finite-design variance. Counts and proportions sum these variances over the union of features. Depth and richness are scalar. A single tool cannot estimate across-tool differences. A single setting contributes no within-tool spread.

The report averages samples inside blocks, then blocks equally, then eligible backgrounds equally. It shows the observed range across backgrounds. The 95% percentile interval resamples independent samples or blocks, keeping their matched runs together and holding backgrounds fixed. The default is 500 draws. Intervals require at least six independent units and the same block set across contributing backgrounds. Few donors give weak uncertainty estimates. An incomplete choice sweep or mismatched sample set is omitted. Zero-depth samples contribute to counts, richness and depth but cannot define proportions. Compare the number of contributing backgrounds and exclusions before comparing steps.

Rerun variance is half the squared difference between two full reruns. Split-sample depth and count vectors are doubled before comparison. Relative abundances remain proportions. For these measures the squared distance between the rescaled halves is divided by four. This approximates full-depth sampling variance under independent sampling with equal halves and inverse-depth variance scaling. Unequal halves, depth-sensitive filtering, shared fitting and correlated reads can break this approximation. Richness uses the unscaled half-depth squared difference divided by two and is descriptive only. The default marker requires a complete split reference and then uses the larger of the rerun and split estimates. A rerun alone cannot estimate sampling noise. A deterministic repeat can yield zero. Missing controls stay blank. These references are descriptive, not hypothesis tests or estimates of bias. Low sensitivity can coexist with poor accuracy. Check known profiles separately.

### When only a subset was analyzed

Each FASTQ verdict describes the analyzed fragments per sample. The report also gives the available depth. For analyzed depth n and available depth N, PROBE projects the split variance for proportions by multiplying by n/N and for counts and depth by N/n, before averaging within blocks and backgrounds. The field `projected_split_noise` excludes rerun noise. It stays blank for richness and missing controls. The approximation assumes stable composition, independent sampling and linear yield. Filtering, pooling and minimum counts can violate those assumptions. The projected noise does not predict the full-data spread or change the observed verdict. Repeat with a larger `--reads-per-sample` cap and the same seed to check. Settings are drawn independently of the split and sampling depth.

### Imported DNA sequences

With no `feature_map.tsv`, unequal-length DNA features are matched within each dataset using the same forward window as the FASTQ analysis. This assumes all sequences begin at a comparable coordinate on the same strand, except for recorded native fixed-front trims. Supply a map if origins, orientations or loci differ. Check the coordinates in `shared_regions.tsv` and original identifiers in `feature_map.tsv`. A dataset without a usable 50-base window receives depth results only. A user-supplied map takes precedence. Imported labels such as OTU identifiers need a map if the same label means different things across runs.

## Audit and replay

`step_impact.tsv` and `effects.tsv` summarize rankings. `backgrounds.tsv`, `tool_sensitivity.tsv` and `feature_sensitivity.tsv` expose the contributions. Inspect `run_status.tsv`, `omitted.tsv`, `sample_metrics.tsv`, `step_reads.tsv`, `counts.tsv`, `feature_map.tsv`, `truth_comparison.tsv` and `cell_retention.tsv` when available. The HTML previews selected rows. The exported tables retain the available results. Large sparse panels still need memory proportional to the stored observations and generated summaries.

Keep the original inputs and run folder. The lock records file hashes, options, seed, thread count, code and runtime identity, optional tool versions and product hashes. Supply `--container-digest sha256:…` with 64 hexadecimal digits and `--database-release` to record external provenance. These are user declarations. Verify checks the saved files. Replay checks the runtime and inputs, reruns the calculation and requires matching analytical tables. For imported matrices, replay repeats the analysis of the supplied outputs. Save the upstream workflow, image and reference independently.

## Compare processing with differences between samples

No group labels are needed. `taxon_sources.tsv` uses at least two samples and two finished main configurations on the same samples and feature coordinates. A feature absent from a run contributes zero. `detected_runs` counts main runs with any positive count for that feature. `main_runs` is the number of finished main pipelines for the dataset. The headline separates affected taxa detected in every main pipeline from those missed at least once. Their share of reads is the sum of their weighted mean relative abundances. A rare taxon can count toward the headline while representing very few reads. Split controls, stress tests, extra matched runs and failed or empty pipelines have no weight. Each workflow gets equal weight, then each configuration within a workflow. Each block gets equal weight, then each sample within a block. Without blocks each sample gets the same weight.

For the observed sample-by-pipeline table, PROBE computes weighted population variances. Sample variance is the variance of the row means. The shared shift is the variance of the column means. The uneven shift is the weighted mean square after subtracting both marginal means and adding back the grand mean. These three terms add to total variance. Processing variance is the last two terms combined. Its ratio to sample variance is blank when the latter is zero. The headline counts positive processing variance at least as large as sample variance, including positive processing shifts when sample variance is zero. A constant feature contributes only to the denominator.

The main view uses relative abundance (`composition`, a fraction of assigned counts). The `counts` rows also vary with sampling depth. Both describe these samples and choices. They do not identify biological causes, infer a population variance or estimate which workflow is most accurate. The cross-sample comparison uses no sample-specific log reference. The read scale is the weighted mean assigned depth. Absolute count differences can exceed it because a redistributed read can contribute to two features. Expected from chance uses the existing split diagnostic in percentage points of total variation.

## Check random splits with ALDEx3

~~~sh
probe sensitivity --inputs ungrouped-report --null-splits 100 -o random-check
probe sensitivity --inputs grouped-report --null-group Control --null-splits 100 -o control-check
~~~

Supply a finished sensitivity folder to verify it and reuse the saved final counts with its seed, draws and gamma. The new folder is a standalone diagnostic. No reads are processed. You can also supply these flags during an original analysis, alongside an optional case/control contrast. In the workbench choose Existing runs and expand the ALDEx3 section. Grouped reports save sample labels in `study_groups.tsv` for reuse. Treat those labels as potentially sensitive. Older grouped reports without labels need the original assignments and imported counts.

Random splits are off by default. Use one group when `groups.tsv` exists, otherwise use all samples. At least four eligible samples are required. Equal halves keep `blocks.tsv` units intact. Odd totals require a randomly omitted singleton. Impossible designs stop with an explanation. A split and its reverse count once. The seed selects distinct partitions without replacement. Each dataset uses the same partitions across all finished main pipelines. The terminal prints the number of scheduled tests before identical tables are reused. PROBE estimates the duration of the split fits from the first three unique tests per dataset, or fewer when there are fewer tests. Startup, table size and worker load can affect this estimate. Each worker reuses an R session and resets the seed for each fit. Use `--threads 2` to fit two pipelines concurrently, including on saved counts. Each concurrent worker needs memory for its own R session and analysis. The default is one. The unpaired ALDEx3 model uses the same scale, seed, draws and BH threshold as the primary test. Random labels cannot preserve a paired case/control contrast. Block assignment alone does not account for correlated observations in the fit.

See `null_plan.tsv`, `null_assignments.tsv` and `null_splits.tsv`. A finding requires a usable effect and BH-adjusted p below 0.05. Under a calibrated complete null, about 5% or fewer of the splits should have any finding. The splits overlap. Use this as a diagnostic. Overlap prevents interpreting the result as an exact error rate. 0% does not show that a pipeline can detect real differences. Failed tests are recorded in `null_failures.tsv` and excluded from both the mean and the percentage. If all fail, both values are unavailable.

## Compare studies

Run `probe summarize out1 out2 out3 -o summary` or choose Finished studies in the workbench. Each input must pass verification and contain a workflow analysis. A repeated dataset name with the same input read fingerprints or imported counts file is counted once per workflow and resolution. The first copy wins. Different inputs with a repeated name get numbered labels. Check that independently exported studies are distinct before combining them.

`dataset_summary.tsv` gives each dataset’s leader, its setting shares and the series-wide range and number of wins for each named setting. `setting_ranges.tsv` and the report show the compact view. Settings match by name even when cut values differ. Interactions and residuals cannot win. Ties, no variation and unidentifiable settings produce no unique winner. Constant outcomes are marked `no variation` in the dataset table and omitted from checks. A workflow comparing only one varied setting stays in the table and cannot supply the headline. Each workflow’s denominator includes all datasets with that workflow, even when an outcome was unavailable. Ranges include only measured shares. Genus and feature results stay separate. Review `checks.tsv` when present for missing noise estimates, different setting lists, ties and failures. No pooled share or p-value is calculated.

## Optional mock composition check

For workflow studies, add `mock_expected.tsv` with columns `sample`, `reference_id`, `region` and `relative_abundance`. Supply one row per mock reference per sample. Use expected fractions summing to one and the exact, strand-oriented ACGT sequence of a common sequenced region for each reference. Declare the region in advance and use native DNA feature sequences that span it. Short regions may be ambiguous. This file is independent of the existing FASTA coverage check.

Identical regions are combined before scoring. Native features that contain exactly one distinct region contribute to that group. Ambiguous, unmatched and unassigned counts share an error category with expected fraction zero. Lost reads stay in the separate retention analysis. `mock_distances.tsv` reports half the sum of absolute differences across these categories. Zero indicates exact agreement and one indicates complete separation. `mock_settings.tsv` averages distances for each option across pairs of finished main runs differing only at that setting, within each sample and workflow. A setting with no matched pair gets no score. Missing or truncated regions can look like error, so check match coverage.

### Descriptive report precision

Table 2 shows the percentage of variation across pipelines attributable to differences between workflow means. It uses the ratio of the two variances averaged over samples. Above 50%, the cause begins with “mostly workflow”. An asterisk and a dark plot outline mark a sequence missing from at least one pipeline in the selected view. Low-abundance points have no outline. The smaller than read-sampling error group compares pipeline SD with binomial sampling SD.

HTML uses four significant digits for measurements. TSVs retain full precision. Large reports use gzip in the browser. If a `report.data.js` file accompanies `report.html`, keep them together when moving the report. Pair tables load on demand in pages of 50.

### Step swaps between standard workflows

Run `probe swaps baselines --inputs reads -o diagnostic` after a normal FASTQ workflow run. Use the original input directory, including any primer and workflow files. PROBE verifies the report and input hashes, then checks reconstructed endpoints against every native sample and sequence count. Both a baseline-only run and a full study with the baseline configurations work. Failed baselines, an empty sample in a path, or an unmatched endpoint stop the diagnostic.

The default paths compare DADA2 with UNOISE, OTU and Swarm when available, plus UNOISE with OTU. Each comparison changes one stage at a time in both ABCD and DCBA order.

| Step | Operation |
|---|---|
| A | Prepare reads. DADA2 filters pairs before inference and merges the inferred mates. Other methods start with merged reads. |
| B | Infer DADA2 variants or build UNOISE, OTU or Swarm clusters. |
| C | Apply the selected DADA2 chimera method or the workflow’s UCHIME method. |
| D | Keep each cluster’s own assignments or recruit to the retained sequences with the baseline VSEARCH settings (97% by default). Swarm applies its seed quality and support filters to its own clusters. |

For mixed paths, VSEARCH merges DADA2-filtered mates for clustering or recruitment. DADA2 treats merged inputs from another workflow as single reads. Swarm’s exclusion of ambiguous bases applies before single-read inference. These combinations are used only to find the cause. They never enter the main report, groups, SDs or findings.

- `step_changes.tsv` gives the fraction before and after each switch and the signed change for every sample and sequence in either path, including zeros in samples where the sequence never occurs. The denominator is reads assigned to the original shared sequence window. The four signed changes sum to the endpoint difference. Multiply by 100 for percentage points.
- `step_effects.tsv` gives half the sum of absolute changes times 100, for each order, with the average, lowest and highest values. If Swarm counting would act on another method’s sequences, that order and its signed change stay blank. The note identifies the unavailable order. All three summaries use the single measurable value. A measured zero still counts. “Depends on the other steps” marks a gap above five percentage points. Step sizes can overlap and need not add to the endpoint distance.
- `step_paths.tsv` records each intermediate combination with its cached block identifiers. `context.json` records input fingerprints, software, threads and seed. The native DADA2 driver saves the filtered mates and pre-chimera counts together. PROBE reuses them across paths.

The same comparisons appear in `merged_step_changes.tsv` and `merged_step_effects.tsv` after adding counts at 97% identity. The main study defines the centroids. Sequences unique to the diagnostic that have no match keep their own IDs. `merged_step_map.tsv` links each exact sequence to its representative. The two views share `step_paths.tsv`.

Columns ending in `dada2_on_merged` mark values that use DADA2 on already merged paired reads. This applies to the intermediate state and both switches touching it. The average inherits the flag if either contributing order uses that state. A minimum or maximum inherits it if a flagged order attains that value, including ties. Single-end input does not trigger this flag.

The cache contains intermediate reads. Keep it local. To resume or repeat with a fresh output directory, supply `--cache diagnostic/cache` or choose a shared cache on the first run. PROBE verifies saved blocks before reuse.
