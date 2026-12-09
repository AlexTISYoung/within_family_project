# Manuscript analysis code

Use `workflows/reproduce.py list` and `config/manuscript_targets.json` to find an analysis by its manuscript figure, table or narrative result.

| Directory | Stage |
| --- | --- |
| `qc/`, `package/`, `ckb/` | Cohort QC, harmonization, effective sample sizes and meta-analysis |
| `ldsc/`, `genomic_sem/` | Heritability, genetic correlations, annotations and between-effect comparisons |
| `analysis/` | Coherent covariance, biological simulations, table assembly and narrative summaries |
| `prscs/`, `fpgs/` | PGI input formatting, MCS validation and paired ratio inference |
| `plots/`, `supplementary_note_plots/`, `howe_et_al/` | Submitted figures and reference comparisons |
| `release/` | Metadata sanitization, prohibited-content audit and snapshot packaging |

External paths come from `config/paths.*`, environment variables or explicit command-line arguments. Full analysis outputs belong in ignored `processed/`; promote only manuscript-relevant aggregate outputs to `results/manuscript/` after validation and a release audit. Cohort and CKB scripts remain available for methods transparency. Their unavailable contributing-cohort GWAS inputs are outside the public replication plan; retaining code does not promise a public cohort-to-publication rerun. See [the public scope policy](../docs/manuscript_scope.md#public-reproduction-scope).

The [cohort aggregate guide](../docs/cohort_aggregate_reproduction.md) runs `analysis/build_supplementary_tables_1_2_v2_workbook.py` and `plots/plot_ea_ldsc_h2_forest_v2.R` with included inputs. These verified routes assemble Supplementary Tables 1–2 and refit/render Supplementary Figure 7 without requiring cohort GWAS files.
