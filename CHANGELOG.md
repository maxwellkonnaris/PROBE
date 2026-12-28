# Changes

## 0.3.2 · 2026-12-28

* Split the analysis and reporting code into smaller functions and reused repeated calculations. We expect ordinary results to stay the same.
* Preserve small effects of settings on counts and sampling depth when read depths differ greatly between workflows.
* Give taxa with constant relative abundance exactly zero variance in taxonomy comparisons.
* Generate reports even when no sequence reaches one read in any sample. Fractional counts remain in the count tables.
* Prefix sample names that would collide with column names in wide TSV tables with `sample:`. Long tables and BIOM exports keep the original names.
* Verify each report file once per check, including during replay. Reject reports whose checksum manifest omits an existing run lock.
* Report conflicting demo options, invalid gamma values, duplicate settings, ambiguous identifiers and inconsistent empty-run declarations before analysis.

## 0.3.1 · 2026-12-27

* A 97% group centre now requires at least two reads across samples in a single finished main pipeline. Repeated single reads in different pipelines do not qualify. **The 97% results can differ from 0.3.0.** Exact sequences retain their original counts.
* DADA2 accepts short overlaps. PROBE first extends cuts to reach 20 bases of overlap when possible. It warns when only 12–19 bases are available.
* When a workflow omits a sequence with at least 0.1% mean relative abundance, the report names the closest full-length relative within 97% identity when available. Probable clustering matches are labelled separately from traced reads.
* When taxonomy is available, genus names appear beside sequence codes. TSV files keep the codes and add a separate genus column.

## 0.3.0

* Match identical genus names across databases even when sequence coverage differs. Recognize renames on shared classified sequences and preserve within-database splits. Only changed assignments and one-sided calls contribute to read disagreement.
* Compare genus, family and phylum assignments in a separate view across databases and bootstrap cutoffs. Sequence-level results remain separate.
* Track which pipelines report each feature and inspect uncertainty for one feature across workflows and settings.
* Explore all three sections in the offline tour with six synthetic samples, eight pipelines and two simulated databases. No external classifier or reference download is required for the tour.

## 0.2.1 · 2026-12-25

* Open with a searchable sequence-by-sample matrix. Compare means and spread across pipelines, inspect a cell or download the view as SVG. Export the complete mean and SD matrices for counts and estimated relative abundance at both available resolutions.
* Show per-sample means, SDs, workflow means, detection and variance contributions. Keep undetected cells in the TSVs and omit them from the interactive sequence table.
* Use sample names and optional labels, add the closest sample comparison and name repeated measurements with `--block-name`. Clarify how to interpret the whole-sample figure.

## 0.2.0 · 2026-12-25

* Restore missing report panels after the omission check. Browser tests now exercise all report menus and fail on page errors.
* Average individual pipeline distances within each workflow pair, then weight each pair equally in panel a. Existing variance shares and mean-profile distances retain their definitions.
* Make study size and effect sizes visible first. Center the figure ticks and adapt the layout for phones. Expand the legend, results and methods when needed.
* Measure the typical merged length for the manual overlap challenge. Record zero retention and check for a collapse below 12 bases of overlap.

### Workflow comparisons

* Compare exact sequences and 97% VSEARCH clusters in parallel, with separate counts, split controls, matched changes, variance shares, findings and missing-sequence records.
* Lead with block-aware effect sizes, settings and assigned-read shares. Copy the generated results and legend, or download the SVG. Supporting detail retains the full breakdown.
* Keep default workflows when adding Swarm, mothur or Deblur. Add `--only`, `--dataset-name`, workflow selection messages and progress estimates.
* Add optional manual checks for duplicate labels, decreasing overlap and sampling variation on disjoint read sets.

### Study summaries

* Report the affected taxa’s share of assigned reads and detection across finished main pipelines.
* Reuse R sessions for random splits, parallelize pipelines with `--threads` and estimate runtime.
* Keep constant outcomes out of checks and single-setting workflows out of summary headlines.

### Study comparisons

* Compare processing with differences among samples and explain study design in each report.
* Check random within-group splits on saved counts with ALDEx3.
* Summarize setting shares across verified reports and score matched choices against expected mock compositions.

### Workflow checks

* Use a shared reference across full and split runs, warn on small references and show count and relative-abundance ranges.
* Filter Swarm clusters by seed quality and support. Remove DADA2 chimeras once after merging sequencing runs.
* Keep Deblur in validation outputs only and exercise Cutadapt on every CI test platform.

### Baselines and diagnostics

* Review baselines independently, trim primers with Cutadapt, separate DADA2 batches and keep stress settings outside the primary grid.
* Separate VSEARCH discovery from recruitment. Use exhaustive search for UNOISE and OTU tables.
* Add optional Swarm, mothur and experimental QIIME 2 Deblur adapters.
* Report sample-level detection, positive log-ratio spread, variance contributions, split references, mock matches, feature overlap, count hashes and ALDEx3 effect ranges.
* Existing run locks require the original source and environment. See [validation and open checks](docs/validation.md).

## 0.1.1

* Assess findings across finished main runs. Report failed and empty runs separately, distinguish nondetection from unavailable tests, and require at least two finished runs to assess stability.

## 0.1.0

* Retain successful configurations after a failed or empty primary run. Report unresolvable setting effects explicitly and show coverage in the workflow selector and reports.
* Exercise the installed wheel and VSEARCH on Linux, macOS and Windows, including Python 3.10 on Linux.
* Maintain the shared DADA2 and ALDEx3 adapters here. Biowzrd tests its copies against this tag.

## 0.1.0.dev2

The Python distribution is now `probe-sequencing` and the import is `probe_sequencing`. The `probe` command is unchanged. Use a fresh environment when migrating an earlier installation to avoid overlapping command launchers.

## 0.1.0.dev1

First independent PROBE development build. Includes the workflow and step sensitivity engines, matrix benchmarks, experimental design, nf-core/ampliseq planning, ALDEx3 stability, a synthetic walkthrough, local browser workbench and JSON interface. Extracted from Biowzrd 0.11.0rc3.dev6.
