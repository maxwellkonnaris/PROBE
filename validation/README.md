# Manual checks on local reads

Run from the source checkout with this PROBE version installed. These checks never run during normal analysis or CI. Supply primer-free FASTQ files, local workflow tools and a fresh output path outside the input folder. No downloads occur. Record the tool versions and choose lengths before running. The examples assume a longest primer-free insert of 260 bases. Replace that value and the cuts for your study.

~~~sh
python validation/check.py identical reads --amplicon-length 260 -o repeated
python validation/check.py damage reads --amplicon-length 260 --cuts 200:160 180:140 130:120 -o damage
python validation/check.py noise deep-sample --amplicon-length 260 --sets 10 --size 5000 -o calibration
~~~

* **Identical** runs the same baseline twice, with the same seed and two labels. The label must contribute zero sampled-count variance. When all variation is zero the check calls this 0% by convention. The regular shares table leaves the undefined percentage blank. DADA2 is the default. Choose one alternative with `--only OTU`, for example.
* **Damage** crosses at least three decreasing paired cuts with DADA2 expected-error limits 2/2 and 2/5. Use a final cut with fewer than 12 bases of overlap for the typical insert. PROBE estimates its length from the read-weighted median of retained sequences at the longest cut across both error limits. The planner still uses `--amplicon-length` for its initial feasibility check. Inspect `retention.tsv` for measured counts and estimated overlap. A pass requires the mean retained count at each subminimum cut to be at least 90% below the last feasible cut and truncation to outrank expected errors for sampled counts. Earlier cuts may retain more reads. Zero retained reads are recorded. Tool failures and missing baseline lengths cannot pass.
* **Noise** requires one library. Ten independent sets of fragment positions plus one separate held-out set of the same even size require at least 55,000 fragments in this example. Omit `--size` to use the largest feasible even size. Sampling is without replacement and mates stay together. The held-out set alone supplies complementary halves. This is a within-library diagnostic. Splitting one library cannot validate information sharing between biological samples.

The noise check freezes baseline settings before subsampling. It compares DADA2 independent, pseudo and pooled inference, UNOISE and OTU. Use `--only DADA2 UNOISE OTU Swarm mothur` to include installed extensions with their required files. Deblur stays outside the main comparison. Expect at least 60 workflow executions with the default ten sets. Use `--seed` and `--threads` to set the random seed and tool threads.

Each row uses one shared sequence window. Observed noise is the mean squared feature difference across distinct set pairs divided by two. Estimated noise uses the squared difference of half counts, or one quarter of the squared difference of half proportions, averaged over features. Ratios in [0.8, 1.25] pass. Zero observed variation and failed tests remain unavailable. This squared-distance check differs from the approximate absolute difference in figure a.

Inspect `report.html`, the plan and the check-specific TSV. Warnings or unavailable checks return nonzero status. To display calibration warnings in a subsequent study, include the applicable `noise_validation.tsv` in its input folder. Only reuse a calibration with comparable depth, data, tools and settings. PROBE matches workflow names and cannot establish comparability.
