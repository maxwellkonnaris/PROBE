![PROBE · Preprocessing Robustness and Outcome Benchmarking Engine](docs/probe.svg)

**Would your finding survive a different preprocessing choice?** [PROBE](https://github.com/maxwellkonnaris/PROBE/releases/tag/v0.3.0) runs the same 16S reads through many reasonable pipelines (workflows such as DADA2 and mothur, each with several settings). It shows what changes, by how much, and why.

**Is it the workflow or its settings?** Every pipeline is two choices, and each one moves the result.

- **Workflow:** the method that turns reads into counts, such as DADA2 or UNOISE.
- **Settings:** the options within that method, such as pooling the samples.

![Animated example. First, the six workflows PROBE compares (DADA2, UNOISE, OTU, Swarm, mothur and Deblur) and the settings it varies in each. Then an example with made-up values: twelve pipelines, from four workflows with three settings each, give different results for the same bacterium. DADA2 with pooled samples is 0.94 above the overall average: 0.50 from choosing DADA2 and 0.44 from pooling the samples. Squared and averaged over all 12 pipelines, the workflow moves are 0.21 and the settings moves are 0.09. Together they make the whole preprocessing uncertainty, 0.30, so workflow is 70% and settings are 30%.](https://raw.githubusercontent.com/maxwellkonnaris/PROBE/75d1a3606fe2f1ab23dd9a6ca0661994c9b9d8cc/docs/uncertainty-split.gif)

**Does that change your finding?** Preprocessing is one source of uncertainty. The next example adds the others: samples, read counts and scale. It uses made-up values for a different bacterium.

![Animated example with made-up values. The question is whether one bacterium is more abundant in treated samples than in controls. One DADA2 pipeline finds a difference. Of nine pipelines run on the same reads, seven find a difference and two do not. The full range of their intervals reaches zero, so the finding depends on the pipeline. A combined interval, centered on the average pipeline, adds up every source of uncertainty, and 27% of it is preprocessing. With 10 times the samples, preprocessing is 44% of what is left. The combined interval then clears zero, but the full range does not.](https://raw.githubusercontent.com/maxwellkonnaris/PROBE/4fbfcdd50d02500c0d2b31dba298b06ff41a6591/docs/six-steps.gif)

The **full range** tells you whether a finding holds in every pipeline. The **combined interval** shows what a typical pipeline says and how much of its uncertainty comes from preprocessing.

## Try it

Needs Python 3.10 or later. The [example](https://github.com/maxwellkonnaris/PROBE/releases/download/v0.3.0/Example.html) uses simulated data and no other programs.

~~~sh
python -m pip install https://github.com/maxwellkonnaris/PROBE/releases/download/v0.3.0/probe_sequencing-0.3.0-py3-none-any.whl
probe demo -o tour
~~~

Open `tour/report.html`.

## Run it on your reads

Put demultiplexed FASTQ files in a folder called `reads`. Check the plan first, then run it.

~~~sh
probe sensitivity --workflows --inputs reads --amplicon-length 260 --plan-only -o plan
probe sensitivity --workflows --inputs reads --amplicon-length 260 -o results
~~~

Replace 260 with the longest expected length of your amplicon without primers. Open `results/report.html`.

PROBE compares DADA2, UNOISE, OTU, Swarm, mothur and Deblur. Choose some of them with `--only DADA2 UNOISE`. It uses the programs you have installed, tells you what is missing and downloads nothing. See [what each workflow needs](docs/sensitivity.md#what-runs).

| Add to `reads` | To |
| --- | --- |
| `primers.tsv` | Remove primers |
| `groups.tsv` | Test findings between two groups with ALDEx3 (add `--case` and `--control`) |
| `negatives.tsv` | Remove contaminants |
| `taxonomy/` | Compare databases such as SILVA and Greengenes2 by genus |

## What the report shows

- Which sequences each pipeline finds, and which setting makes one appear or disappear
- How much counts and relative abundances change between workflows and between settings
- Which findings keep their direction and significance in every pipeline
- How much uncertainty comes from samples, reads, scale and preprocessing

PROBE measures disagreement, not error. It cannot tell you which pipeline is right, or see an error that all pipelines share.

[Guide](docs/guide.md) · [Methods and input files](docs/sensitivity.md) · [Compare your own count tables](docs/benchmark.md) · [Find public data with Biowzrd](https://github.com/maxwellkonnaris/biowzrd) · [Cite](CITATION.cff) · [GPL-3.0](LICENSE)
