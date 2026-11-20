# Release validation — 20 November 2026

The cleanup and validation used the four submitted November 20 reference files identified in `config/manuscript_targets.json`. Source manuscripts were treated as scientific reference material. The source files were not edited.

| Check | Result |
| --- | --- |
| Python test suite | 178 tests passed in a clean extracted snapshot with the pinned external SNIPar dependency supplied. Two optional checks requiring cached original simulation runs were skipped. The working-tree suite passed 179 tests before the final exclusion guard; all 10 affected runner/figure tests then passed, including a new submitted-cell parity test. |
| Source syntax | 100 Python files, 54 shell files and 31 R files parsed successfully. |
| Figure regeneration | Figures 1, 3, 4, 5 and Supplementary Figures 4, 5, 8, 9 ran successfully and were visually inspected. |
| Coherent covariance | All 204 S4 cells agree: 180 numerical cells at relative tolerance 1e-11 and 24 blank/undefined cells. Cannabis/extraversion have metadata only; their covariance fits are outside the release scope. |
| Biological simulations | All 30 conditions and 150 saved fits compiled; submitted S3 means/Monte Carlo SEs agree at relative tolerance 1e-11. A separate relocated fixture verified compilation of current-code outputs without historical absolute paths. |
| S3/S11 aggregate rebuild | `workflows/reproduce.py tables` ran successfully in the clean extracted snapshot using release files alone. All 180 S3 statistic/undefined cells and all 874 S11 numeric/blank cells agree with the submission. |
| Cohort table assembly | S1 cell values agree exactly; all 204 keyed S2 rows agree numerically, including fractional effective N for binary outcomes. This does not recover final input manifests. |
| Cross-trait results | 496 eligible S9 pairs; 31 AAFB and 31 BMI comparisons in SF9. |
| Narrative results | Medical/non-behavioural comparisons, LDSC intercept counts (17 DGE, 29 population), and all four 13-PGI testing families reproduce the reported summaries. |
| Paired PGI ratios | All 65 submitted difference/SE/signed-Z/P/BH values agree at relative tolerance 1e-11. |
| Paired logistic calibration | Fresh 100-replicate run: 98 valid, 94.90% coverage, 5.10% two-sided rejection. Both convergence failures are retained in the failure report. |
| SNIPar dependency | Local checkout is clean at the recorded exact commit; remote availability was not checked. |
| Release content | Staged files are audited for GWAS summary-statistic files, variant-level association tables and private paths, including Office metadata. Packaging fails on findings. |

Numerical/CLI checks of the continuous and logistic paired-ratio methods also passed. Relevant model-based effect SEs remain distinct from the sandwich SEs used for ratios. The signed one-sided empirical tests and the two-sided simulation calibration tests retain their different hypotheses.

No full empirical rerun from original cohort GWAS or participant data was performed. Missing final cohort manifests, incomplete GWS selection provenance, output-assembly limits and manuscript ambiguities remain documented in [reproduction_gaps.md](reproduction_gaps.md). The release archive includes its own file hashes and final content-audit report. Existing Git history is outside this archive and has not been scrubbed.
