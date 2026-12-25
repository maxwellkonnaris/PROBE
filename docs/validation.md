# Validation record

These checks exercise software behavior on known inputs. They do not establish which workflow is most accurate on other studies.

## Run a baseline before a grid

Put demultiplexed reads in a dedicated folder. Declare the upper insert length and all study-specific settings before inspecting the outcome. See [input formats](sensitivity.md#what-runs). To score a mock, add `mocks.tsv` with columns `sample` and `reference`. The sample must match the FASTQ stem after stripping the mate suffix. The reference is an unaligned DNA FASTA inside the same input directory. Supply the observed strand. For the tutorial, the row is `Mock_S280_L001` and `HMP_MOCK.v35.fasta` separated by a tab.

```sh
probe sensitivity --workflows --inputs reads --amplicon-length 260 --baseline-only -o baseline
probe verify baseline
probe replay baseline --inputs reads -o repeat
```

Use new directories. An uppercase COMPLETE marker only indicates the report was written. Check `run_status.tsv` for each planned run. Review `sampling.tsv`, `step_reads.tsv` and `mock_accuracy.tsv` before scaling up. Replay checks the same source, input and tool fingerprints and compares the locked analytical tables. Reinstall the exact revision when replaying an older run.

The mock score uses exact same-strand substring matches against deduplicated reference sequences. `exact` counts observed native features with any hit. `references_hit` counts distinct references covered by at least one observed sequence. A short region can match several references. Neither quantity estimates strain sensitivity. Unmatched read percentage uses assigned reads as denominator. Lost reads stay in retention tables. An unmatched sequence could also result from reference incompleteness or orientation. No universal pass threshold is imposed.

## Observed checks on Linux

* **[DADA2 tutorial](https://benjjneb.github.io/dada2/tutorial.html).** Used the 20 MiSeq SOP libraries including the mock, DADA2 1.38.0, seed 42, one thread and the study override `truncation=240:160`. The direct R adapter yielded 293 variants before chimera removal, 232 after removal and 96.40374% of merged counts retained. All 20 observed mock variants matched exactly. The full PROBE baseline reproduced all 1,641 positive sample–variant counts and 124,249 retained reads. Both routes use the same underlying R implementation. UNOISE and OTU also completed on these libraries.
* **[mothur MiSeq SOP](https://mothur.org/wiki/miseq_sop/).** Used the mock and F3D0 libraries, V4 alignment, training set 9, mothur 1.48.5 and two differences in preclustering. An independent `get.groups` and `seq.error` check of the retained mock against the supplied reference gave 64 unique sequences, 4,048 reads and an overall error rate of 0.000065108. This agrees with the current SOP. The earlier 58 and 4,046 targets were not used. The final mock contained 35 OTUs. The three-difference alternative also finished.
* **Five baselines together.** F3D0 and the mock ran through DADA2, VSEARCH 2.33.0 UNOISE and OTU, Swarm 3.2.0 and mothur. Both Swarm settings were also exercised separately. One-thread replay of the five baselines reproduced all locked tables, including native and projected hashes. This two-library check used the planner’s cuts, unlike the 20-library tutorial override. DADA2 gave 18 exact mock variants here. Differences in libraries and cuts prevent attributing that change to either factor alone.
* **[Callahan Extreme](https://github.com/caporaso-lab/mockrobiota/tree/master/data/mock-12).** Tested the first 5,000 paired records with the author-supplied reference. DADA2, UNOISE, OTU and Swarm finished. This deliberately bounded prefix tests input compatibility, including SRA mate suffixes. It cannot measure full-depth rare-variant recovery.
* **[Balanced M35](https://www.frontiersin.org/journals/microbiology/articles/10.3389/fmicb.2020.550420/full) and [Nearing HMP](https://www.ebi.ac.uk/ena/browser/view/ERR2245496).** The installed wheel processed the first 1,000 pairs each from ERR777695 and ERR2245496. Study-specific anchored primer assumptions retained 958 and 982 pairs, respectively. UNOISE, OTU and Swarm each finished on both prefixes. This verifies handling of two raw layouts. No accuracy score was assigned.
* **Full VSEARCH grid.** Two 1,500-pair libraries produced 16 primary configurations, 32 split controls and three stress runs. All 51 finished and replayed exactly. All 26 sample-feature cells had a magnitude estimate, but none had a complete set of comparable split ratios because some reference features disappeared. The ratio was left blank. A separate two-library DADA2 baseline and its three stress runs also completed with four distinct native hashes.
* **Statistics and reports.** The regression suite covers identical configurations, a multinomial sample with known multiplicative effects and interaction, permutation, shuffled labels, missing observations, split scaling and an incomplete grid. A synthetic ALDEx3 comparison with three finished main runs, one failure, split controls and genus aggregation was inspected in headless Chrome. The curve and sample table rendered for a selected feature. These tests establish neither interval coverage nor general biological validity.

## Open validation

* Full-depth accuracy checks remain open for [Balanced](https://www.ebi.ac.uk/ena/browser/view/PRJEB6244), [Nearing](https://www.ebi.ac.uk/ena/browser/view/PRJEB24409) and Extreme. The prefixes were selected by file order. They cannot support performance rankings or estimates of rare-variant recovery.
* The [QIIME 2 Deblur example](https://amplicon-docs.qiime2.org/en/latest/references/plugins/deblur/) needs a live QIIME 2 environment. Current tests cover command construction, the forward manifest and BIOM-to-sequence accounting using a fixture. Check the official 120-base example, feature counts, exported statistics and retention before primary use.
* Cross-study accuracy, known-abundance error, negative controls, technical replicates, binned-quality model calibration, alternative thread counts and empirical interval coverage remain separate checks. One agreement check on two libraries does not cover all configurations.
* The [methods audit](methods-audit.md) is a protocol awaiting registration and extraction. Treat main levels as candidate choices. Do not describe them as frequency estimates from the literature.
