# Submitted manuscript scope

This release covers the manuscript submitted on 20 November 2026. The machine-readable inventory is [manuscript_targets.json](../config/manuscript_targets.json). It records the identities and SHA-256 checksums of the four submitted reference files, 35 numbered outputs, eight text-only targets, retained entrypoints, required input variants and reproduction status.

The numbered outputs are main Figures 1–5 and Table 1, Supplementary Figures 1–12, Supplementary Tables 1–12 and Supplementary Note Figures 1–5. Scope includes results reported in prose and the simulations reported in the Supplementary Note.

## Public reproduction scope

The code inventory covers the submitted manuscript, including methods that cannot be rerun from public inputs. Public empirical reproduction starts from released meta-analysis results; it does not aim to reconstruct the entire study from its contributing cohorts.

CKB summary statistics cannot be shared. Contributing-cohort GWAS summary statistics generally cannot be shared either. CKB and analyses requiring those unreleased cohort inputs are therefore **code-only** for public reproduction. These are scope exclusions, not missing-data tasks to resolve in a later public release. Methods code and relevant aggregate results remain in the repository.

The exception is a **meta-analysis result already released publicly that happens to contain one cohort**: it remains a valid input to the public meta-analysis workflows. This does not make the underlying cohort GWAS, other cohort releases or pre-QC files available. The independent UKB BOLT comparison statistics are outside the restriction; their genome-wide and GWS comparison targets remain in scope with their existing provenance requirements.

| Output | Public scope |
| --- | --- |
| Supplementary Table 6 (CKB) | Methods code and submitted aggregate table retained; no public refit from CKB GWAS |
| Supplementary Figures 1–2; Note Figures 1–4 | Cohort/QC methods code retained; no intended public upstream rerun |
| Supplementary Figure 7 | Seven included cohort estimates support verified plotting and random-effects fits; no public upstream cohort heritability refit |
| Supplementary Tables 1–2 | Included aggregate inputs support verified table assembly; Table 1 retains submitted metadata and three effective sample sizes; no public recomputation from cohort GWAS |

The [cohort aggregate guide](cohort_aggregate_reproduction.md) gives executable commands for Supplementary Tables 1–2 and Figure 7. Their inputs contain only the submitted cohort rows, with no participant records or variant-level GWAS statistics. Their registry status remains `aggregate_only_restricted_inputs` to distinguish these validated aggregate routes from the excluded upstream analyses.

The numbered inventory below describes manuscript coverage, not a promise of public empirical reproduction for every output. The SSGAC guide, aggregate redraws and simulations retain their documented scope. MCS analyses continue to require authorized MCS access.

## What belongs in this release

Keep the code and necessary helpers for submitted analyses, together with relevant aggregate statistics, figures, intermediate results, simulation outputs and spreadsheets. Exclude GWAS summary-statistic files, including per-SNP GWAS files generated during simulations. These inputs can be supplied or generated locally outside version control. Do not treat every TSV, CSV or workbook as a GWAS summary-statistic file: the unit represented by a row and its contents determine the classification.

No server-specific deployment paths or unused analysis pipelines belong in the release. Relevant metadata and provenance should use configurable inputs and repository-relative paths. The cross-mate analysis is maintained in the separate [FGWAS_meta_xAM repository](https://github.com/rborder/FGWAS_meta_xAM); this repository does not duplicate it.

| Analysis family | Submitted outputs |
| --- | --- |
| Cohort QC, effective sample sizes and reference-GWAS checks | Supplementary Tables 1, 2 and 12; Supplementary Figures 1–2; Note Figures 1–4 |
| European meta-analysis and univariate EA comparison | Table 1; Supplementary Table 4; Supplementary Figure 3 |
| CKB analysis | Supplementary Table 6 |
| Genome-wide covariance and independent BOLT comparison | Figure 1; Supplementary Table 4; Supplementary Figure 5 |
| Mechanism simulations | Figure 1; Supplementary Figure 4; Supplementary Table 3 |
| Genome-wide significant loci | Figure 2; Supplementary Table 5 |
| Heritability and cohort/Howe comparisons | Figure 3; Supplementary Table 7; Supplementary Figures 6–7; Note Figure 5 |
| Cross-trait genetic correlations | Figure 4; Supplementary Tables 8–9; Supplementary Figures 8–9 |
| Cross-mate analysis, external repository | Supplementary Figure 10; Note section 4 |
| Functional enrichment of EA and height | Supplementary Figures 11–12 |
| MCS PGI validation and paired ratios | Figure 5; Supplementary Tables 10–11; Note sections 5–6 |

## Scope decisions that matter

All 30 mechanism conditions are included. This includes neutral controls, the single-generation stratification pilot, the assortative-mating/selection sensitivities and the stratification–selection–ascertainment factorial. Figure 1 selects ten conditions: A1, A2, A3, A4, A6, B3, C2, D3, D4 and D7. Each condition uses five replicates; the supplementary simulation output retains all 30 conditions.

The linear and logistic PGI-ratio calibration simulations described in Note section 6.5 are included. Broad investigations of heteroskedasticity, covariance pooling, LDSC-intercept correction, alternative cohort combinations or other mechanisms are excluded unless they are necessary implementation helpers for a submitted target.

The medical non-behavioural comparison in the Discussion, the LDSC-intercept significance counts, the eight-trait genome-wide external BOLT comparison and the PGI significance/FDR summaries are explicit reproduction targets. Generating only the figures would omit these results.

Cannabis and extraversion remain phenotype metadata in Supplementary Tables 10–11; their numerical rows in Table 11 are blank. The submitted PGI analysis uses 13 eligible PGIs. EA and cognitive-performance PGIs have additional validation outcomes, while the paired EA ratio test uses GCSE grades. Discovery age restrictions in Table 10 must not be applied as ages of the MCS validation participants.

The Howe shrinkage discussion is an algebraic derivation, not authorization to retain every development simulation about that estimator. With the stated assumptions, the retained-effect target is the DGE-on-population regression slope, correlation multiplied by the DGE/population RMS ratio. The manuscript's equal-variance, correlation-0.8 example therefore implies 20% shrinkage.

## Input variants must remain distinct

The main European meta-analysis, the non-unified FinnGen/UKB covariance analysis, leave-MCS-out prediction analysis, external BOLT comparison and CKB analysis use different inputs. Their code must not share a generic `meta_latest` input; retaining the CKB input definition documents the historical analysis and does not make it a public reproduction target. The registry describes each variant, the relevant filters and the external data required.

The primary meta-analysis combines FinnGen R12 unified HapMap3 results with R10 non-HapMap3 results and applies the stated cohort-overlap exclusions. The covariance analysis instead uses non-unified FinnGen and UKB inputs. PGI discovery excludes MCS. The GWS analysis uses the stated discovery-selected SNP sets and independent BOLT population effects.

## Meaning of reproduction status

`candidate_code_identified` means relevant source is present; it does not certify a fresh run or numerical agreement with the submission. `validated_from_submitted_aggregates` identifies checked figure regeneration, numerical summaries or table assembly from submitted/validated aggregate inputs. `code_only_restricted_inputs` marks analyses excluded from public upstream reruns; `aggregate_only_restricted_inputs` preserves aggregate checks while excluding recomputation from cohort GWAS. Other statuses distinguish incomplete input provenance, remaining final assembly, curated metadata and externally maintained work. See [reproduction gaps](reproduction_gaps.md) before interpreting a successful code or import check as full scientific reproduction.
