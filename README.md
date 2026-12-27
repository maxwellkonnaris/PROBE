![PROBE · Preprocessing Robustness and Outcome Benchmarking Engine](docs/probe.svg)

# PROBE

**Would your finding survive a different preprocessing choice?** PROBE compares workflows on the same sequencing samples. It shows which settings change counts, where detected features disappear and whether the direction and significance of ALDEx3 findings persist.

## How PROBE checks one finding

A pipeline is a workflow, such as DADA2 or mothur, plus its settings. Different reasonable pipelines can give different answers from the same reads. PROBE shows how much that matters for your data.

![Animated example with made-up values. The question is whether one bacterium is more abundant in treated samples than in controls. One DADA2 pipeline finds a difference. Of nine pipelines run on the same reads, seven find a difference and two do not. Joined into one range, the intervals reach zero, so the finding depends on the pipeline. Preprocessing is 27% of the uncertainty. With 10 times the samples, preprocessing makes up 44% of what is left and the range still reaches zero.](docs/six-steps.gif)

*Made-up values, to show the idea.*

1. **Start with one pipeline.** It gives an estimate and a 95% interval, but the interval ignores the choice of pipeline.
2. **Run other reasonable pipelines.** The reads stay the same. Only the workflow or its settings change.
3. **The true effect is unknown.** PROBE does not say which pipeline is right. It measures how much they disagree.
4. **Join the intervals into one range.** If at least one pipeline has no error of its own and a valid interval, this range contains the true effect at least 95% of the time. If the range reaches zero, the finding depends on the pipeline or is not clear in any of them.
5. **See where the uncertainty comes from.** Samples, read counts, unknown true totals (scale), workflow and settings.
6. **Add more samples.** This projection shrinks the sampling parts only, so preprocessing makes up more of what is left.

You can step through this in the report for any sequence (ASV or OTU) in your data. Comparing two groups needs group labels. Without them, the same steps use estimated relative abundance.

**Preprocessing Robustness and Outcome Benchmarking Engine** · Python 3.10+ · GPL-3.0-only · Version 0.2.1

[Download 0.2.1](https://github.com/maxwellkonnaris/PROBE/releases/tag/v0.2.1) · [Open the MiSeq example offline](https://github.com/maxwellkonnaris/PROBE/releases/download/v0.2.1/Example.html) · [Methods and inputs](docs/sensitivity.md) · [Matrix comparisons](docs/benchmark.md) · [Soil example](docs/atacama.ipynb)

## Try it with no study files

In a fresh Python environment, run

~~~sh
python -m pip install https://github.com/maxwellkonnaris/PROBE/releases/download/v0.2.1/probe_sequencing-0.2.1-py3-none-any.whl
probe workbench
~~~

If you downloaded the source, run `python -m pip install .` from the extracted folder instead. The install includes NumPy. The distribution is **`probe-sequencing`**. Use `probe` at the command line or `python -m probe_sequencing` from Python. The [0.1.1 release](https://github.com/maxwellkonnaris/PROBE/releases/tag/v0.1.1) remains available for Biowzrd. The unrelated `probe` project on PyPI is a different application.

Click **Run example → Open report**. The offline example compares six synthetic samples, eight processing configurations and sixteen split controls. It needs no external sequencing tools. The first view compares sequences across samples. Select a cell to open that sample’s details. Open **Figure legend** or **Results paragraph** to copy the text, or download the SVG. Open **Supporting detail** to switch outcomes, select workflow A or search for Maple. The tour uses named features, so there is no DNA to cluster. These are simulated counts for learning the interface.

The same example works from a terminal.

~~~sh
probe demo -o tour
probe verify tour
probe replay tour -o repeat
~~~

Open **tour/report.html**. The full TSV tables and checksums are beside it. Always choose a fresh output directory.

## What can I learn without groups?

The [MiSeq example](https://github.com/maxwellkonnaris/PROBE/releases/download/v0.2.1/Example.html) uses 20 libraries from the [DADA2 tutorial](https://benjjneb.github.io/dada2/tutorial.html), including its mock, with the original FASTQ basenames. The three baseline runs show differences between workflows. There is only one configuration per workflow, so the example cannot assess changes in settings. The built-in `probe demo` uses synthetic data to show both effects.

**All samples at a glance** shows the mean in each cell and uses darker blue for more disagreement across pipelines. An asterisk marks a sequence that at least one workflow never reports in that sample. Gray means no pipeline reported it. Hover for workflow means, select a cell to inspect the sample, or download the visible matrix as SVG.

Choose a sample to see its 15 most abundant sequences and a searchable table of all sequences. Switch between counts and estimated relative abundance. The bars show spread across finished pipelines, and the colored dots show each workflow’s mean.

**The whole sample in one number** compares workflows, settings and samples on a 0–100 scale. **Your samples** shows each sample’s closest comparison. Add `names.tsv` with columns `sample` and `label` to the input folder for labels alongside original IDs.

Supply `blocks.tsv` to distinguish independent units from repeated samples. Without groups, findings are not tested.

With shared DNA sequences and VSEARCH installed, the figure compares **exact sequences** and **similar sequences merged at 97%**. A sequence that a workflow did not report separately may be represented by another cluster member. Merging can also hide differences between close relatives. The original counts and shares stay available. See [how to read the figure](docs/sensitivity.md#how-to-read-the-figure).

To check random group labels on saved counts, use `probe sensitivity --inputs tour --null-splits 100 -o check`. This optional check requires R and ALDEx3. The tour has only ten distinct splits, so it schedules 80 tests. The terminal estimates runtime after the first few fits. Use `--threads 2` to run two pipelines concurrently. For grouped studies also supply `--null-group NAME`. Test the actual contrast during analysis with `--case NAME --control NAME`.

Compare finished workflow reports with `probe summarize out1 out2 out3 -o summary`. Open `summary/report.html` to see which settings led across studies and how far the shares ranged. See [study comparisons](docs/sensitivity.md#compare-processing-with-differences-between-samples) for weighting, limits and optional mock scores.

## Choose your starting point

| What you have | What to do |
| --- | --- |
| Two or more count matrices | [Compare matched samples](docs/benchmark.md) with `probe benchmark --matrices a.tsv b.tsv -o comparison` |
| Results from multiple pipelines | [Import a design and counts](docs/sensitivity.md#inspecting-or-importing-results) with `probe sensitivity --inputs runs -o review` |
| Demultiplexed amplicon FASTQs | Review a plan first, then run the selected workflows below |
| A processing question outside amplicons | Use `probe design --assay bulk -o guide` for a planning guide. External pipelines must supply the actual results. |
| A public study accession | Use [Biowzrd](https://github.com/maxwellkonnaris/biowzrd/tree/main) to discover, download and inspect data before comparison |

### Compare complete 16S workflows

~~~sh
probe sensitivity --workflows --inputs reads --amplicon-length 260 --plan-only -o plan
probe sensitivity --workflows --inputs reads --amplicon-length 260 --baseline-only -o baselines
probe sensitivity --workflows --inputs reads --amplicon-length 260 -o comparison
probe verify comparison
~~~

To compare merging before and after DADA2 denoising, run `probe merge-order comparison --inputs reads -o merge-check`. The [separate diagnostic](docs/PROBE-plan.md#part-4-targeted-question-kept-separate) uses a verified paired-read report and writes its own tables.

To trace differences between standard workflows, run `probe swaps baselines --inputs reads -o diagnostic`. [Step swaps](docs/sensitivity.md#step-swaps-between-standard-workflows) compare read preparation, denoising or clustering, chimera removal and counting in both orders. The diagnostic uses the original reads and stays separate from the main report.

Replace 260 with your longest plausible primer-free insert in bases. Omit it for single-end reads. Planning reads all input qualities and checks mate pairing. Open **plan/report.html** and review the options and run count before executing. See `workflow_plan.tsv` for the number of runs and `coverage.tsv` for the settings. PROBE compares each one-setting change against the standard and estimates variation from up to 16 balanced pipelines per workflow. Only standard pipelines get two half-read controls. Baseline-only runs skip the controls. Check retention and any known mock against the [validation record](docs/validation.md). Stress tests stay separate.

The paired-read default includes **DADA2, UNOISE, OTU, Swarm, mothur and Deblur**. Restrict it explicitly with `--only DADA2 UNOISE OTU`. Before execution PROBE checks local programs and references for the selected workflows. It downloads nothing. Inspect `workflow_levels.tsv` for each setting's tier, source status and URL. `--include-candidates` adds separate comparisons outside the main estimates. See [requirements and inputs](docs/sensitivity.md#what-runs) and the [Part 1 settings](docs/PROBE-plan.md#part-1-settings-for-every-step-and-workflow).

For optional local checks of duplicate labels, deliberately short overlap and read-sampling variation, see [manual validation](validation/README.md).

### Follow a finding

Add `groups.tsv` and `--case treated --control baseline` to the analysis for a two-group contrast. This requires a local **ALDEx3** installation. PROBE uses observed integer counts and defaults to gamma 0.5. See [finding stability](docs/sensitivity.md#which-conclusions-move) for pairing and sample requirements.

| Question | Inspect |
| --- | --- |
| How large are individual pipeline differences? | `effect_points.tsv` and `merged_effect_points.tsv` |
| How much variation occurs between workflows? | `workflow_shares.tsv` and `workflow_distances.tsv` |
| Which settings matter within a workflow? | Select that workflow and compare shares and matched changes. Check sampling variation on the standard pipeline |
| Does the leading setting depend on a single option? | `workflow_omissions.tsv` |
| Which runs failed or lost a sample? | `run_status.tsv` and `workflow_status.tsv` |
| Where did disappearing features go? | `read_fates.tsv` when trace evidence exists. Counts alone cannot establish destinations. |
| How much does one taxon move in a particular sample? | Search the feature in the report. Download `cell_variability.tsv` and `cell_components.tsv` for every sample. |
| Did labels or read retention change? | Inspect `matching_audit.tsv` and `step_reads.tsv` |
| What effect sizes survived? | Select a tested feature to see the ALDEx3 curve. Read `effect_bounds.tsv` for the range across tested configurations. |
| Which findings changed? | `taxon_profiles.tsv`, `pipeline_effects.tsv` and `conclusions.tsv` when tests are enabled |

## Interpretation

Shares describe successful main runs. Each workflow with at least one successful configuration has equal weight, then each successful configuration within it has equal weight. A setting's share uses its own workflow's variance as the denominator. Zero variation has no percentage split. Interactions are grouped in the complete-workflow view. A failed or empty run excludes only that configuration. Failures can bias the result. Confounded settings are marked unresolved. Check missing runs, effect sizes and split controls before interpreting a ranking.

A stable result may still be inaccurate. A shared forward window or a common genus name cannot establish biological equivalence. Unclassified reads, aggregation and database coverage can all change the comparison. [Read the statistical assumptions and failure modes](docs/sensitivity.md).

## Automation and development

~~~sh
probe schema sensitivity
probe --json demo -o automated
probe request docs/example.json --plan
python -m pip install -e ".[test]"
python -m pytest -q
~~~

JSON requests use the same typed arguments as the CLI. The browser binds to loopback and accepts relative paths in a dedicated workspace. Don't serve a shared or untrusted directory.

PROBE was extracted from [Biowzrd at d0b0888](https://github.com/maxwellkonnaris/biowzrd/tree/d0b0888765526f46cdfed50b3093a32c648f7485). Both packages can be used independently. Biowzrd currently accepts stable PROBE 0.1.x. Run PROBE 0.2.1 independently in a separate environment. Older Biowzrd sensitivity reports remain readable. Use their original build for locked replay.
