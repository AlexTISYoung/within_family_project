# Manuscript figures

Scripts for plotting figures used in the main text and supplementary figures.
`python workflows/reproduce.py redraw` runs the supported workbook and aggregate
redraws listed in the root README.

Supplementary Figure 7 has a separate [cohort aggregate command](../../docs/cohort_aggregate_reproduction.md#supplementary-figure-7).
Set `EA_LDSC_H2_V2_TSV` to the included seven-cohort `ea_h2_forest.tsv` and
`EA_LDSC_H2_V2_OUT_DIR` to an ignored output directory, then run
`plot_ea_ldsc_h2_forest_v2.R`. This fits the submitted random-effects models from
saved cohort estimates; the upstream cohort LDSC analyses remain outside public
reproduction scope.
