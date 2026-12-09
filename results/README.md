# Included results

`submitted/` contains the authoritative November 20 supplementary workbook with only embedded folder metadata removed. Its receipt records both hashes and the exact ZIP member changed.

`manuscript/` contains aggregate covariance, simulation and MCS PGI inputs that were checked against the submitted tables, regenerated figure outputs, and manuscript narrative summaries. The aggregate-input receipt describes their validation and provenance limits. The curated figures are regenerated versions, not copied original artwork.

`manuscript/cohort_aggregates/` supplies the 204 submitted cohort–phenotype records and reference correlations for Supplementary Tables 1–2, plus the seven EA cohort estimates for Supplementary Figure 7. Its `validation.json` records file hashes and numerical checks. Follow the [cohort aggregate guide](../docs/cohort_aggregate_reproduction.md) for these table and figure commands; they are separate from `workflows/reproduce.py tables` and `redraw`.

There are no GWAS summary-statistic files or participant records in this directory. Full model runs and private provenance remain outside the release. Regenerate the figures supported by `python workflows/reproduce.py redraw` or use the separate cohort aggregate commands above. Inspect `config/manuscript_targets.json` for figures requiring external inputs.
