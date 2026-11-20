# Included results

`submitted/` contains the authoritative November 20 supplementary workbook with only embedded folder metadata removed. Its receipt records both hashes and the exact ZIP member changed.

`manuscript/` contains aggregate covariance, simulation and MCS PGI inputs that were checked against the submitted tables, regenerated figure outputs, and manuscript narrative summaries. The aggregate-input receipt describes their validation and provenance limits. The curated figures are regenerated versions, not copied original artwork.

There are no GWAS summary-statistic files or participant records in this directory. Full model runs and private provenance remain outside the release. Regenerate these figures with `python workflows/reproduce.py redraw`, and inspect `config/manuscript_targets.json` for figures requiring external inputs.
