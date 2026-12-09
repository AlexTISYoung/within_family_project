# Reproduce Supplementary Tables 1–2 and Figure 7 from cohort aggregates

The files in `results/manuscript/cohort_aggregates/` contain the aggregate inputs
used for the submitted Supplementary Tables 1–2 and Supplementary Figure 7.
They contain cohort-level counts, effective sample sizes, genetic correlations,
and heritability estimates. They contain no individual records or variant-level
GWAS statistics. Source-file and log paths have been removed; source-file join
keys use opaque identifiers such as `aggregate:height:ukb`.

| File | Rows | Purpose |
| --- | ---: | --- |
| `table2_cohort_statistics.tsv` | 204 | Effective sample sizes and variant counts for the submitted cohort–phenotype rows |
| `table2_reference_correlations.tsv` | 204 | Corresponding reference-GWAS genetic correlations: 149 estimates and 55 missing results |
| `ea_h2_forest.tsv` | 7 | EA direct and population heritabilities and standard errors for the cohorts displayed in Supplementary Figure 7 |
| `validation.json` | — | Input hashes and verification results |

These inputs support assembly of the tables and re-estimation of the Figure 7
random-effects models. Recomputing the original cohort estimates, sample sizes,
or reference-GWAS correlations requires the relevant upstream data and manifests.
The identifiers in these files are join keys, not downloadable file locations.

## Supplementary Tables 1–2

Run from the repository root with the Python dependencies in
`environments/requirements-analysis.txt`:

```sh
python scripts/analysis/build_supplementary_tables_1_2_v2_workbook.py \
  --source-workbook results/submitted/Tan_supplementary_tables_revision_Nov_20_2026.xlsx \
  --cohort-stats results/manuscript/cohort_aggregates/table2_cohort_statistics.tsv \
  --reference-rg results/manuscript/cohort_aggregates/table2_reference_correlations.tsv \
  --output processed/cohort_aggregate_reproduction/Supplementary_Tables_1_2.xlsx
```

The submitted workbook supplies formatting and Table 1 cohort metadata. Table 1
effective sample sizes are updated from the aggregates where available; the
submitted values for the Finnish Twin Cohort, Botnia Family Study, and China
Kadoorie Biobank are preserved. Table 2 numerical cells are rebuilt from the two
TSVs. The new workbook also includes review notes and a source audit; the
submitted workbook is not overwritten.

All 204 Table 2 rows are included, covering 34 phenotypes and 16 cohort labels.
The package contains only the cohort–phenotype rows displayed in that table.
Missing reference correlations stay blank. FinnGen R10 post-QC counts use the
saved counts of variants remaining after removal of R12 overlap. For the 62
binary-phenotype rows, the saved effective sample sizes use the recorded
`v2_binary_scaled_saved_median` correction; this preserves the submitted numbers.
A new calculation from variant standard errors can differ slightly because the
saved medians had already been rounded, as recorded in the generated review notes.

Verification compared all 140 Table 1 cells and all 2,060 Table 2 cells, including
blank cells, with the submitted workbook. Strings and blanks matched exactly;
numerical cells matched within `1e-13` absolute or relative tolerance. This is
table reconstruction from saved aggregates, not a new validation of the upstream
cohort analyses.

## Supplementary Figure 7

The R script requires `dplyr`, `readr`, `stringr`, and `metafor`.

```sh
EA_LDSC_H2_V2_TSV="$PWD/results/manuscript/cohort_aggregates/ea_h2_forest.tsv" \
EA_LDSC_H2_V2_OUT_DIR="$PWD/processed/cohort_aggregate_reproduction/figure_s7" \
Rscript scripts/plots/plot_ea_ldsc_h2_forest_v2.R
```

The input contains the seven cohorts displayed in the submitted figure:
Estonian Biobank, Finnish Twin Cohort, Generation Scotland, Lifelines, QIMR,
Swedish Twin Registry, and UK Biobank. Each retained estimate has standard error
below 0.25. Negative heritability estimates are retained. Estimates from the four
cohorts not displayed in the submitted figure are not distributed here.

The script computes 95% confidence intervals and fits separate REML
random-effects models for the direct and population estimates. It writes PNG
and PDF figures, cohort estimates, model summaries, and an empty omitted-row
table. The fitted means are `0.0609837641910841` (direct; SE
`0.07169116464502567`) and `0.15631833069932055` (population; SE
`0.02445634164827753`). All 56 cohort-level numerical outputs and 24 model-summary
values reproduced the saved manuscript outputs within `1e-12` absolute or
relative tolerance. The rendered cohort labels, estimates, confidence intervals,
and model labels were also checked against the submitted figure.

To check the table inputs and reconstruction automatically:

```sh
python -m pytest tests/test_cohort_aggregate_inputs.py
```
