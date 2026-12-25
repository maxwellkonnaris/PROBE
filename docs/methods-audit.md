# Protocol for a 60-paper audit of 16S preprocessing settings

**Status** — Draft for registration. No sampling or extraction has been performed. Freeze this file, the query, the sampling rule and any amendments in a dated registration before retrieving the sampling frame. Save the registration URL and Git commit alongside the final extraction.

## Question and sampling frame

Estimate how often authors explicitly report each preprocessing choice among open-access studies in three environments. The unit is one original research paper. Search Europe PMC for publications from 1 January 2022 through 31 December 2026 after the window closes. Save the dated full result list and API request with the registered materials. Append one of the three environment clauses to the following base query with AND.

```
OPEN_ACCESS:Y AND IN_EPMC:Y AND FIRST_PDATE:[2022-01-01 TO 2026-12-31]
AND (TITLE_ABS:"16S rRNA" OR TITLE_ABS:"16S rDNA" OR TITLE_ABS:"16S amplicon")
AND (TITLE_ABS:sequencing OR TITLE_ABS:amplicon)
```

| Stratum | Additional clause | Target |
| --- | --- | --- |
| Human gut | (TITLE_ABS:human OR TITLE_ABS:patients OR TITLE_ABS:participants) AND (TITLE_ABS:stool OR TITLE_ABS:fecal OR TITLE_ABS:faecal OR TITLE_ABS:gut) | 20 |
| Soil | (TITLE_ABS:soil OR TITLE_ABS:rhizosphere) | 20 |
| Aquatic | (TITLE_ABS:marine OR TITLE_ABS:freshwater OR TITLE_ABS:seawater OR TITLE_ABS:river OR TITLE_ABS:lake) | 20 |

Include primary empirical studies processing short-read 16S marker data from the target environment. Exclude reviews, protocols, simulations, benchmark-only studies, reanalyses starting at count tables and studies with no accessible methods. Include papers with vague methods. Requiring a tool name would bias estimates of missing reporting. Record exclusion reasons, inaccessible supplements and any ambiguous eligibility decisions.

Deduplicate by normalized DOI, then PMCID when DOI is absent. Use the final journal version. For multi-environment papers, use the first qualifying stratum in the table. Within each stratum sort ascending by the hexadecimal SHA-256 of the UTF-8 text `PROBE-v1|stratum|identifier` using the table stratum spelling and lowercase identifier. Break ties by PMCID. Screen in order through 20 eligible papers or exhaustion. Do not replace a paper because its settings are missing.

## Extraction and analysis

Record one row per paper, workflow and applicable setting. Keep reviewer, identifier, year, environment, region, layout, sequencing platform, tool and version, setting, verbatim value, standardized value, source location, reporting status, decision and reason. Use explicit, cited-only, not reported, conflicting and inapplicable as statuses. Do not infer defaults from package names. Review the main methods, supplements and linked analysis code separately. Independently double-check the first five eligible papers in each stratum and all conflicts. Resolve disagreements before calculating proportions.

Extract primer handling, length cuts, quality and ambiguity thresholds, error learning, pooling, merge rules, chimera removal, clustering identity, singleton handling, recruitment input and search limits, preclustering, Deblur minimums and Swarm distance and grafting. Record database release and downstream filtering separately. For each level, report distinct papers using it, papers using the applicable workflow, papers reporting that setting and the number missing. Papers using multiple levels may contribute to several numerators. Report results by stratum. A combined result gives equal weight to the three strata. It cannot estimate worldwide practice.

Keep evidence for author defaults, published use, data-dependent rules and deliberate stress tests separate. A common choice can perform poorly on mocks. Record any change to the proposed grid with its evidence and rationale before running the main study. Preserve the extraction, screening log and deviations with the final analysis.
