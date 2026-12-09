# MCS PGI weights and scoring

`workflows/pgi.py` replaces the historical trait-specific PRS-CS and scoring launchers for the submitted MCS validation. It constructs both direct-effect and population-effect PGIs for the 13 eligible traits. It does not run the older UKB, SBayesR or clumped-PGI analyses.

Verify the 13 discovery inputs with the [additional input guide](additional_meta_inputs.md).

Copy `config/pgi.example.json` to a local configuration and supply the external input paths and Python environments. Relative paths in this configuration resolve against the configuration file's directory. Keep the local configuration and all GWAS inputs outside the release. `discovery_provenance` must identify the actual leave-MCS-out discovery manifest; the assertion and filename alone cannot prove that MCS was excluded.

The recovered leave-MCS-out files use the layout `<trait>/meta_v2_nomcs.sumstats.gz`. Set each configuration `sumstats` entry to its corresponding file; these are distinct from the main `meta_v2` release. Inputs must have whitespace-separated columns `SNP`, `A1`, `A2`, `chromosome`, `pos`, `direct_Beta`, `direct_N`, `population_Beta` and `population_N`, plus `direct_P` and `population_P`. The historical names `direct_pval` and `population_pval` are also accepted, independently for each effect; `_P` takes precedence if both names are present.

The formatter reads only the seven columns needed for the selected effect and BIM output, in one full pass through the data after inspecting the header. It retains the first occurrence of each SNP in the PRS-CS summary and all input rows in the BIM, as before. Effective N remains the integer-truncated median of all nonmissing values in the selected effect's `_N` column, including duplicate SNP rows; the helper loads only that column. No effect estimates, P values or effective-N values are rescaled. The PRS-CS reference is the UKB European HapMap3 panel. MCS observed genotypes are PLINK BED prefixes with chromosome `@` placeholders; imputed-parent prefixes omit `.hdf5`. The expected SNP IDs are chromosome:position.

Inspect a plan without running commands or creating outputs:

```sh
python3 workflows/pgi.py --config /path/to/pgi.local.json --traits height --dry-run
```

Check input files, summary-file columns and configured tool availability:

```sh
python3 workflows/pgi.py --config /path/to/pgi.local.json --validate
```

Run all weights and scores, or use `--stage weights` and then `--stage scores`:

```sh
python3 workflows/pgi.py --config /path/to/pgi.local.json --stage all
```

`--traits` may select a subset for a controlled rerun, but it cannot add traits outside the submitted set. A dry run checks configuration structure; add `--validate` to also check the real files. Validation does not install packages, run scientific analyses or establish that the supplied inputs have the required scientific provenance.

For each trait and effect, the workflow formats the summary input and computes its median effective N, runs PRS-CS on chromosomes 1–22 with seed 1 and automatic shrinkage, validates and concatenates the 22 chromosome weight files, then formats the weights with chromosome:position IDs. snipar computes offspring and parental PGIs from the same weights, retaining its original assortative-mating adjustment and `--scale_pgs` behavior. No phenotype is supplied to this score-construction call, so it does not implicitly fit a different regression model.

The workflow produces `weights/<trait>/<effect>/`, `scores/<effect>/<trait>.pgs.txt`, logs and a stage manifest under `output_root`. It refuses to overwrite expected existing outputs. A failed stage leaves its logs and manifest for diagnosis; use a new output directory for a fresh run. The `scores` stage can use weights produced by a successful `weights` stage.

Participant-level PGIs and genotypes remain local. The intermediate `meta.sumstats` files are GWAS summary statistics and must not be added to Git. The release policy permits relevant aggregate model outputs, plots and spreadsheets after the regression stage.

Use the retained MCS regression and paired-ratio scripts after scoring. Their phenotype, covariate and kinship inputs must match the manuscript, including the age-at-menarche rank-complete design, ever-smoker logistic model and additional EA/cognition outcomes. This scoring workflow does not replace phenotype preprocessing or establish that final cohort manifests have been recovered.
