# Reproduction scope and provenance

The release provides manuscript-scoped code and retained aggregate artifacts. The main `meta_v2` summary statistics are available from the [SSGAC December 2026 release](https://thessgac.com/papers/18); [the reproduction guide](ssgac_sumstats.md) explains the supported analyses from those downloads. Public empirical reproduction is limited to eligible targets and does not include CKB or analyses requiring unreleased contributing-cohort GWAS. The target inventory distinguishes available components from outputs whose final assembly or input provenance is incomplete. Figure redraws, statistical summaries and selected table assemblies have been verified from submitted or validated aggregates; original cohort-level empirical analyses have not been rerun.

## Analyses outside public empirical reproduction

CKB GWAS summary statistics are unavailable for sharing. Contributing-cohort GWAS generally cannot be shared. Their upstream analyses are retained as methods code, not as targets awaiting a future public-data release. This excludes the CKB refit, cohort QC diagnostics and cohort-by-cohort heritability refits from the intended public pipeline. Supplementary Tables 1–2 and Figure 7 have runnable aggregate reproduction routes, and the submitted CKB table remains available.

Released meta-analysis results with a single contributing cohort remain eligible public inputs. This exception applies to the released meta-analysis file, not to other raw, pre-QC or cohort-specific versions. Independent UKB BOLT statistics and the dependent GWS comparisons are outside this restriction and retain their existing reproduction scope. See the [target-by-target scope policy](manuscript_scope.md#public-reproduction-scope).

## Historical cohort manifests

Final cohort/trait manifests would document input identities, checksums, exclusions and analysis versions for the original cohort-to-meta-analysis computation. Older trait-specific JSON files do not establish that provenance. Their absence is a historical provenance limitation, not a requirement to obtain or publish restricted cohort GWAS before using the released meta-analysis workflows.

The main meta-analysis, non-unified covariance meta-analysis and leave-MCS-out prediction analysis remain distinct inputs. For retained reruns, record the identity, release, effect scale and cohort inclusion/exclusion metadata of the appropriate analysis-level inputs. Preserve cohort-overlap exclusions and the R12/R10 split. These requirements do not restore the excluded cohort-level or CKB reruns to the public pipeline.

## GWS discovery and clumping provenance

The submitted analysis uses fixed selected-locus sets for height, BMI, EA and neuroticism, followed by independent BOLT comparisons. The exact original discovery files, checksums, reference panel and clumping command provenance are not fully established. Retained selected-locus aggregate results do not establish that selection provenance.

Use the manuscript's discovery sources, P < 5e-8, PLINK 1.9, r² = 0.01 and 1,000-kb window. Do not regenerate different lead sets and label them the submitted result. Document the provenance gap alongside the existing covariance estimator and results.

## Verified aggregate reproduction and remaining assembly

Main Figures 1, 3, 4 and 5 and Supplementary Figures 4, 5, 7, 8 and 9 have been regenerated from submitted or validated aggregate inputs. The 30 simulation conditions match Supplementary Table 3, the coherent covariance collector matches 180 numerical and 24 blank/undefined covariance cells in Table S4, and the final Table S11 assembler preserves all 874 numeric/blank cells in its data area.

The included cohort-statistics and reference-correlation TSVs now support reconstruction of all 140 S1 cells and 2,060 S2 cells from the checkout. S1 retains cohort metadata and effective sample sizes for FTC, Botnia and CKB from the submitted workbook. Seven included EA cohort estimates also reproduce all 80 numerical cohort/model outputs for Supplementary Figure 7. See the [commands and validation details](cohort_aggregate_reproduction.md). These routes use saved aggregate estimates; they do not recompute the underlying cohort GWAS, effective sample sizes or LDSC estimates. Final production-manifest provenance remains incomplete and upstream cohort recomputation remains outside public scope.

The medical comparison now reads the submitted S4/S7/S9 layouts and uses the stated 13-trait category. Explicit helpers reproduce LDSC significance counts and the 13-PGI prediction, NTC and paired-ratio testing families. These are implemented targets rather than outstanding schema adaptations.

Main Table 1 and the complete Table S4 still combine multiple upstream analyses; validated covariance content does not establish a complete final assembler. Supplementary Tables 1, 10 and 12 contain curated metadata. Diagnostic panels for sampling correlations and example cohort QC plots are code-only because their contributing-cohort inputs cannot be shared. The 16-trait Howe comparison also requires confirmation of the current-estimator input. The registry marks these remaining distinctions explicitly.

The PGI weights/scoring launcher, regression helpers and final S11 compiler are available. The eligible numerical scope is 13 PGIs, 17 PGI/outcome combinations and 34 combination/weight rows, with 13 paired comparisons. Separate linear and logistic calibration harnesses include the paired logistic null experiment from Note 6.5, whose fresh 100-replicate run reproduced 98 valid fits, 94.90% coverage and 5.10% two-sided rejection. Numerical tests and reproduction from aggregate estimates do not establish that final discovery manifests or participant inputs have been recovered.

## Environment and upstream source

The environment manifests separate declared dependencies, versions stated in the manuscript and versions observed on the audit machine. They are not a reconstruction of the original analysis environment. The shell and document-inspection Python runtimes lack the complete scientific stack; the separate scientific-validation runtime used for tests and figure rendering is also recorded. PRS-CS and LDSC need their own compatible environments; installing every dependency into the newest Python is not a verified setup.

The audited snipar checkout is commit `0615057abaca1aa9d2882239fdf671079dc24576`, with a clean working tree when inspected. The repository keeps this dependency as an ignored checkout at `tools/snipar_latest`, rather than vendoring upstream source, examples and data. The source URL is the public repository named by the manuscript; availability of this exact commit from that remote has not been verified by the audit. See [environment notes](../environments/README.md).

## Manuscript ambiguities to preserve in validation

| Item | Evidence to reconcile |
| --- | --- |
| Selection plus uncorrelated IGEs | Supplementary Table 3 gives V_S = 20 for this condition; the nearby Note section 3.5 wording refers to V_S = 60. Use the recorded condition definition and compare it with both sources. |
| EA heritability comparison with Howe | The main-text cohort-comparison paragraph reports 7.2%, whereas Note section 7.3 reports 8.3%. Identify whether these refer to different estimators or aggregation before choosing a validation reference. |
| Cross-trait reference | The genetic-correlation Methods paragraph refers to Supplementary Table 6, while the cross-trait matrices/tests are in Tables 8–9. Use content and labels, not the erroneous cross-reference. |
| Cross-mate reference | The Methods paragraph points to Note section 5; the cross-mate methods are in section 4. This workflow is maintained externally. |

Mathematical expressions extracted from Word can lose radicals or superscripts. Validate formulas against the original document, not a plain-text extraction alone. These ambiguities are reported without altering the submitted manuscript.

## Acceptance for a scientific rerun

For a target within the retained reproduction scope, supply its appropriate inputs and compare outputs with the submitted figures/tables and retained aggregate results. Check trait and pair membership, exclusions, estimator versions, effect scales, singular/undefined results, uncertainty estimates, hypothesis direction and FDR families. Record seeds and numerical tolerances. Distinguish a clean checkout, passing implementation tests and successful figure regeneration from an empirical rerun. The excluded cohort-level and CKB analyses are not public-reproduction acceptance requirements.
