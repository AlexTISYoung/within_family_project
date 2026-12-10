# Within-family manuscript reproduction

Code and aggregate results for the manuscript submitted on 20 November 2026. The release is limited to analyses reported in the main text, supplementary figures, supplementary tables and supplementary note. [The target inventory](config/manuscript_targets.json) maps 43 numbered and narrative targets to code, inputs and known limitations.

The main European-ancestry `meta_v2` summary statistics (34 phenotypes) are now available from the [SSGAC data portal, December 2026 release](https://thessgac.com/papers/18). [Download and reproduction instructions](docs/ssgac_sumstats.md) cover filename mapping, input checks, heritability, cross-trait correlations, baseline-LD and functional enrichment.

For the alternate covariance and leave-MCS-out inputs, the [additional input guide](docs/additional_meta_inputs.md) provides Cloudflare downloads, file checksums, SSGAC alias checks and analysis commands. The [BOLT and GWS guide](docs/bolt_gws_inputs.md) covers independent UKB comparisons and fixed reference inputs.

Public empirical reproduction starts from released meta-analysis results. CKB and contributing-cohort GWAS analyses whose summary statistics cannot be shared are outside that scope; their code and relevant aggregate results remain available for methods transparency. Released meta-analysis files remain usable when a phenotype has only one contributing cohort. The independent UKB BOLT and GWS comparisons remain in scope. Their [input manifest and commands](docs/bolt_gws_inputs.md) cover the eight BOLT files and four fixed GWS tables. See [the scope policy](docs/manuscript_scope.md).

GWAS summary-statistic files and participant-level inputs are external. Relevant aggregate statistics, figures, simulation summaries and spreadsheets are included. Cross-mate analyses are maintained in the separate repository identified by the manuscript.

## Contents

| Location | Purpose |
| --- | --- |
| `workflows/` | Entry points for manuscript reproduction and PGI construction/scoring |
| `config/` | Portable paths, phenotype definitions, target inventory and example PGI configuration |
| `scripts/` | Cohort QC, meta-analysis, LDSC, GenomicSEM, PGI models, simulations, figures and release checks |
| `gws_comparison/` | Coherent covariance estimation for the four selected-locus comparisons |
| `tools/snipar_coherent/` | Coherent covariance estimator and CLI |
| `simulation_correlate_mechanisms/` | Biological-mechanism simulation source |
| `results/submitted/` | Submitted supplementary workbook, with private folder metadata removed |
| `results/manuscript/` | Validated aggregate inputs, regenerated figures and narrative summaries |
| `environments/`, `docs/`, `tests/` | Dependency records, methods/provenance and implementation checks |

## Start with the available aggregate results

Use a Python environment with the packages listed in [requirements-analysis.txt](environments/requirements-analysis.txt), plus the R packages in [dependencies.json](environments/dependencies.json). The recorded environments are dependency inventories and validation observations; they are not the recovered original manuscript lockfiles. See [environment notes](environments/README.md) before setting up the external tools.

From the repository root:

```sh
python workflows/reproduce.py list
python workflows/reproduce.py redraw
python workflows/reproduce.py tables
python workflows/reproduce.py summaries
```

`redraw` regenerates Figures 1, 3, 4 and 5 and Supplementary Figures 4, 5, 8 and 9. It reads the submitted workbook and the validated aggregate snapshots, and writes to the ignored `processed/reproduction_from_submitted/` directory. Choose a subset with `--targets figure_3 figure_4`, or another destination with `--output`. `summaries` reproduces the medical/non-behavioural, LDSC intercept and PGI significance comparisons. These are result checks and figure redraws; they do not refit models from cohort data. Rounded spreadsheet inputs can differ from original full-precision plotting inputs.

`tables` rebuilds Supplementary Tables 3 and 11 from the released simulation and PGI aggregates, using the submitted workbook for metadata and formatting. It preserves the submission's blank and undefined cells.

Supplementary Tables 1–2 and Supplementary Figure 7 have separate [reproduction commands](docs/cohort_aggregate_reproduction.md) using the included cohort aggregates. The table builder reproduces all submitted cells, preserving Table 1 metadata and three effective sample sizes from the workbook. The figure command refits the two random-effects models from the seven displayed cohorts. These routes do not require cohort GWAS; upstream cohort estimation remains outside public scope.

The repository workbook has exactly the submitted worksheet contents and formatting. Only Excel's embedded absolute-folder metadata was removed; original and release checksums are recorded in [its provenance receipt](results/submitted/provenance.json). Original source documents were left unchanged.

## Rerun analyses with external inputs

Copy `config/paths.example.env` to the ignored `config/paths.local.env`, set your input/reference/tool/output locations, then source it in your shell. Input manifests may use the `${WF_DATA_ROOT}` and `${WF_REFERENCE_ROOT}` placeholders resolved by the shared path helpers. Keep GWAS inputs and participant data in ignored or external directories; write full intermediate runs under `processed/`.

Entry points expose their required inputs through `--help`:

```sh
python workflows/reproduce.py run covariance -- --help
python workflows/reproduce.py run collect-covariance -- --help
python workflows/reproduce.py run bolt -- --help
python workflows/reproduce.py run gws -- --help
python workflows/reproduce.py run compile-simulations -- --help
python workflows/reproduce.py run compile-pgi -- --help
```

The covariance workflow uses the non-unified FinnGen/UKB meta-analysis, the original LD reference and 200 deletion refits. The collector validates fitted standard errors and applies the three submitted testing families. The GWS workflow starts from the four harmonized selected-locus input sets supplied externally. The BOLT workflow defaults to the eight submitted comparisons.

For mechanism simulations, run the retained drivers for the initial, joint-mechanism, pilot and factorial conditions, then `compile_all_mechanism_simulations.py`; all 30 submitted conditions are included. The compiler accepts four input-root options and verifies the current estimator hashes by default. Recompiling saved submission-era fits requires explicit `--provenance-mode submitted-historical`. The exact driver mapping is in the target inventory. Simulation GWAS files are generated locally and excluded from the release.

For MCS PGIs, follow [the PGI workflow](docs/pgi_workflow.md). It covers the 13 eligible PGIs, leave-MCS-out discovery, PRS-CS weights and SNIPar scoring. The table compiler preserves the 19 submitted metadata rows, including blank numeric cells for cannabis and extraversion, and fills the 17 modeled PGI/outcome pairs. The pinned external SNIPar dependency is documented in `environments/dependencies.json`; it is not bundled with upstream examples or data.

The [scope and provenance notes](docs/reproduction_gaps.md) distinguish code-only cohort analyses from the input, environment and assembly requirements of retained reproduction targets. Historical cohort manifests describe the original analysis; recovering unavailable cohort GWAS is not part of the public reproduction plan.

## Check and package a release

Install pytest for the checks. Tests exercising SNIPar also require the pinned dependency; `python scripts/release/bootstrap_snipar.py` verifies an existing checkout. See the packaging notes below for its explicit install mode.

```sh
python -m pytest tests -q
python scripts/release/audit_release.py
python scripts/release/build_release.py
```

The builder produces an audited archive in `dist/`, with a file/checksum manifest. It excludes working data, GWAS files, private machine/server paths, caches, external checkouts and Git history. [Packaging details](docs/release_packaging.md) describe its inclusion rules and deterministic archive checks.

This repository starts from the audited manuscript snapshot with a new Git history. It derives from the [original within-family project repository](https://github.com/JonJala/within_family_project); the original development history is not inherited here. The manuscript and source documentation identify the scientific contributors and methods.
