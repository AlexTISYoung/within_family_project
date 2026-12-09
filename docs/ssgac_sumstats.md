# Reproduce manuscript analyses from the SSGAC release

The main European-ancestry `meta_v2` summary statistics are available from the [Tan et al. SSGAC data page](https://thessgac.com/papers/18), under **Family-GWAS summary statistics (Tan et al., December 2026 update)**. The release covers 34 phenotypes and 15 cohorts. Sign in or register through the portal and download the phenotype files, `tan_2024_readme.txt` and `tan_2024_release_note.pdf`.

The filenames retain `tan_2024_` even for this December 2026 release. For example, height is `tan_2024_height.gz` and EA is `tan_2024_educational_attainment.gz`. Use the release identity and accompanying README, rather than the filename year alone, to identify the data. The complete filename-to-trait mapping is in [ssgac_meta_v2_files.json](../config/ssgac_meta_v2_files.json).

This guide starts from the released meta-analysis. It covers direct/population heritability and cross-trait genetic correlations, the baseline-LD comparison, and EA/height functional enrichment. It preserves the effect definitions and filters used by the manuscript code. The existing [target inventory](../config/manuscript_targets.json) describes the scope of the other analysis entry points. CKB and analyses requiring unreleased contributing-cohort GWAS are outside the intended public rerun pipeline; their methods code is retained separately. Released single-cohort meta-analysis results remain usable in this guide. The independent UKB BOLT comparison is outside that restriction. See [public reproduction scope](manuscript_scope.md#public-reproduction-scope). A successful rerun of the steps below does not establish that every manuscript analysis has been reproduced.

For covariance fits and PGI discovery, follow the [additional input guide](additional_meta_inputs.md). Two of those inputs can use a main SSGAC file after the helper checks its decompressed content.

## 1. Prepare the downloaded files

Run commands from the repository root, using Bash or a compatible shell. Keep the unmodified portal downloads in `data/ssgac_downloads/` or another local directory. Both `data/` and `processed/` are ignored by Git. No GWAS files should be committed, including the intermediate files generated below.

```sh
python3 scripts/analysis/prepare_ssgac_meta_v2.py \
  --source-dir data/ssgac_downloads \
  --output-dir data/meta_v2 \
  --check-only

python3 scripts/analysis/prepare_ssgac_meta_v2.py \
  --source-dir data/ssgac_downloads \
  --output-dir data/meta_v2
```

The helper validates the requested files and native columns, records SHA-256 checksums, and creates local links such as `data/meta_v2/height_meta_v2.sumstats.gz`. It uses the exact portal filename mapping without changing the data. Keep the original downloads in place while using the links. Use a fresh output directory for another download or release. For a small trial, add `--phenotypes height bmi` to both commands; the default stages all 34 traits.

The checksums identify your input files; they are not a comparison with a publisher-supplied checksum manifest. Keep the downloaded README/release note with your local run records.

## 2. Install tools and reference data

Use the Python and R dependencies in [the environment notes](../environments/README.md). The GenomicSEM implementation used here is version 0.0.5. For the baseline-LD and stratified-LDSC steps, follow the pinned CBIIT LDSC checkout and compatibility-patch instructions in those notes, and set `WF_LDSC_PYTHON` to its compatible Python interpreter.

Obtain HapMap3 and European LD-score reference data from the links in the [GenomicSEM resources](https://github.com/GenomicSEM/GenomicSEM/wiki/2.-Important-resources-and-key-information) and [LDSC documentation](https://github.com/bulik/ldsc). Arrange them as:

```text
data/genomic_sem/
  PH3_Reference/w_hm3.snplist
  ld_ref_panel/eur_w_ld_chr/
    1.l2.ldscore.gz ... 22.l2.ldscore.gz
    1.l2.M_5_50 ... 22.l2.M_5_50
```

Retain the other files from the reference archives. The same European LD-score directory supplies `ld` and `wld` for GenomicSEM. Record reference archive versions and checksums; an updated LD reference can change numerical results.

Set the local paths and select the 32 manuscript traits whose direct effective N exceeds 5,000:

```sh
export GENOMIC_SEM_META_V2_DIR="$PWD/data/meta_v2"
export GENOMIC_SEM_REF_DIR="$PWD/data/genomic_sem"
export GENOMIC_SEM_OUT_DIR="$PWD/processed/ssgac_meta_v2/single_trait"
export SHEET3_V2_XLSX="$PWD/results/submitted/Tan_supplementary_tables_revision_Nov_20_2026.xlsx"
export WF_LDSC_TRAITS="$(python3 -c 'import json; d=json.load(open("config/traits.json")); print(",".join(t["code"] for t in d["phenotypes"] if t["code"] not in {"cannabis", "extraversion"}))')"
```

For a trial with only height/BMI downloads, set `WF_LDSC_TRAITS=height,bmi`. Subset runs are useful for checking setup; their multiple-testing adjustments are not the manuscript's full testing families. Use fresh run directories when changing inputs, software, references or analysis modes. The analysis scripts can reuse existing results; `--force-munge` and `--force-ldsc` explicitly rerun their respective stages.

## 3. Prepare the effect-specific LDSC files

```sh
Rscript scripts/genomic_sem/single_trait_genomic_sem_local.R \
  --v2-filters --munge-only --check-files

Rscript scripts/genomic_sem/single_trait_genomic_sem_local.R \
  --v2-filters --munge-only
```

These preparation commands process all 34 traits, including the two low-N traits retained in the descriptive Table S8 matrix. For a trial with only height/BMI staged, add `--phenotypes=height,bmi`. For each trait this writes `direct.sumstats.gz`, `population.sumstats.gz` and `ldsc_v2_filter_stats.tsv` under `GENOMIC_SEM_OUT_DIR`. Preparation alone needs the released summary statistics, HapMap3 list and submitted workbook. It does not fit a model.

The reader uses `SNP`, `A1`, `A2`, `freq`, `direct_N`, `direct_Z`, `direct_P`, `population_N`, `population_Z` and `population_P`. Column names are case-sensitive. `--v2-filters` retains HapMap3 variants, A/C/G/T alleles, strict MAF > 0.05, finite Z and N, 0 < P <= 1, and effect-specific N at least 0.8 times the corresponding submitted HapMap3 median in Table S4. It removes subsequent duplicate SNP IDs; GenomicSEM then performs its own munging. The filtering report records the retained counts. The existing code excludes P=0 rows; do not silently replace these with a P-value floor when reproducing it.

These manuscript analyses use the **multivariate** `direct_*` and `population_*` fields. The portal's general recommendation to use `direct_uni_Beta`/`direct_uni_SE` for most standalone DGE analyses is distinct from reproducing these joint comparisons. In particular, do not substitute `direct_uni_*` into these commands. Multivariate binary-trait `_N` values are already on the balanced case/control scale and must be used as supplied. The README's factor-of-four adjustment applies only to binary-trait `direct_uni_N`, which this workflow does not use.

Alleles are oriented to A1. Use SNP IDs and harmonized alleles for matching; the released `pos` column can contain coordinates from a different genome build. `cptid` contains the HRC-aligned GRCh37 position. The preparation above preserves the supplied estimates and does not reinterpret coordinates or rescale the effects.

## 4. Direct versus population heritability: Figure 3 and Table S7

```sh
Rscript scripts/genomic_sem/single_trait_genomic_sem_local.R \
  --v2-filters --without-reference --phenotypes="$WF_LDSC_TRAITS" --check-files

Rscript scripts/genomic_sem/single_trait_genomic_sem_local.R \
  --v2-filters --without-reference --phenotypes="$WF_LDSC_TRAITS"

export H2_RESULTS_PATH="$GENOMIC_SEM_OUT_DIR/h2_diff_results_numeric.tsv"
export PREVALENCE_FILE="$PWD/results/manuscript/metadata/liability_prevalences.tsv"
export LDSC_SAMPLE_PREV=0.5
export H2_LIABILITY_OUT_DIR="$GENOMIC_SEM_OUT_DIR"
Rscript scripts/genomic_sem/apply_liability_scale_h2.R

unset WF_SUBMITTED_TABLES
export H2_RESULTS_PATH="$GENOMIC_SEM_OUT_DIR/h2_diff_results_liability_numeric.tsv"
export WITHIN_FAMILY_FIGURE_OUT_DIR="$PWD/processed/ssgac_meta_v2/figures"
Rscript scripts/plots/make_h2_plot.R
```

`--without-reference` fits the two released effect types together and retains their jackknife covariance for the heritability-difference test. It omits the optional third GWAS from this run. With identical inputs and LD references, GenomicSEM computes the same direct/population estimates and covariance entries; an optional synthetic equivalence check is provided in `tests/test_genomic_sem_reference_equivalence.R`.

The first output is on the observed scale. `apply_liability_scale_h2.R` applies the recorded population prevalences and balanced sample prevalence of 0.5 to the 11 eligible binary traits. The prevalence file contains trait-level metadata, with a [provenance receipt](../results/manuscript/metadata/provenance.json). Compare the liability-scaled estimates, standard errors, differences and BH-adjusted P values with Table S7. Cannabis and extraversion are excluded from this fitted comparison. The prevalence file intentionally contains only the eligible binary traits.

Unsetting `WF_SUBMITTED_TABLES` matters: when that variable is set, the plotting helpers read the submitted spreadsheet instead of your newly fitted results.

## 5. Cross-trait correlations: Figure 4, Tables S8–S9, Figures S8–S9

```sh
export GENOMIC_SEM_MUNGED_DIR="$GENOMIC_SEM_OUT_DIR"
export GENOMIC_SEM_OUT_DIR="$PWD/processed/ssgac_meta_v2/cross_trait"

Rscript scripts/genomic_sem/cross_trait_genomic_sem.R \
  --v2-filters --check-files
Rscript scripts/genomic_sem/cross_trait_genomic_sem.R \
  --v2-filters

export CROSS_TRAIT_RESULTS_PATH="$GENOMIC_SEM_OUT_DIR/cross_trait_results_numeric.tsv"
Rscript scripts/plots/make_rg_plot.R
export RG_QQPLOT_INPUT="$CROSS_TRAIT_RESULTS_PATH"
export RG_QQPLOT_OUTPUT_DIR="$WITHIN_FAMILY_FIGURE_OUT_DIR"
Rscript scripts/plots/rg_qqplot.R
Rscript scripts/plots/plot_aafb_bmi_cross_trait_rg_v2.R

python scripts/genomic_sem/format_cross_trait_results_xlsx.py \
  --input "$CROSS_TRAIT_RESULTS_PATH" \
  --output "$GENOMIC_SEM_OUT_DIR/Supplementary_Table_9.xlsx" \
  --sheet-name "Supplementary Table 9"
```

The full run attempts all 561 pairs of the 34 released traits for the Table S8 matrix, including cannabis and extraversion. With `--v2-filters`, only the 496 pairs among the 32 traits with direct effective N above 5,000 enter the Table S9/Figure 4 testing family and BH correction. The plotters and Table S9 formatter select that family. Do not use `--filtered-table-only` when producing Table S8; it would omit the two low-N traits. Check every pair's status; a partial run must not be described as reproducing the full matrix or the submitted adjusted P values. A trial can use `--phenotypes=height,bmi --pairs=height:bmi`, but should write to a separate trial directory. Table S8 corresponds to `direct_population_rg_matrix.tsv` (compare phenotype labels and the two effect triangles, rather than relying on row order); Table S9 corresponds to the eligible numeric tests. The explicit formatter command above uses the submitted table number.

## 6. Baseline-LD and functional enrichment

For the following analyses obtain **baseline-LD v2.2**, Phase 3 European frequencies and HapMap3 regression weights without the MHC, following [LDSC's partitioned-heritability instructions](https://github.com/bulik/ldsc/wiki/Partitioned-Heritability). Keep the complete baseline archive, including annotation files. Use this layout (the `*` ranges over chromosomes 1–22):

```text
data/ldsc_baseline/extracted/
  baselineLD.*.l2.ldscore.gz
  baselineLD.*.l2.M
  baselineLD.*.l2.M_5_50
  baselineLD.*.annot.gz
  1000G_Phase3_frq/1000G.EUR.QC.*.frq
  1000G_Phase3_weights_hm3_no_MHC/weights.hm3_noMHC.*.l2.ldscore.gz
```

After setting up the pinned LDSC checkout described in the environment notes:

```sh
python scripts/ldsc/run_baseline_ld_direct_h2.py \
  --python "$WF_LDSC_PYTHON" \
  --ldsc-py "$PWD/data/ldsc_baseline/ldsc_cbiit_patched/ldsc.py" \
  --input-dir "$PWD/processed/ssgac_meta_v2/single_trait" \
  --prevalence-file "$PREVALENCE_FILE" \
  --out-dir "$PWD/processed/ssgac_meta_v2/baseline_ld"
```

This regenerates the baseline-LD direct-heritability sensitivity analysis and its comparison with the submitted standard-LDSC estimates (Figure S6). It uses the same effective-N eligibility and binary-trait liability conversion.

For Figures S11–S12, also place the Cahoy neuron, astrocyte, oligodendrocyte and gene-control annotation/LD-score files in `data/ldsc_cahoy/`. The recorded source is the `GenomeDataAnalysis6/Analysis/Input/Cahoy_1000Gv3_ldscores/` directory of the [University of Tokyo teaching archive](https://genome.m.u-tokyo.ac.jp/files/StatGenSummerSchool2025_GenomeDataAnalysis6.zip). Expected prefixes are `Cahoy.{1,2,3,control}.{chromosome}.l2`, each with `.ldscore.gz`, `.M` and `.M_5_50`, plus `Cahoy.{1,2,3,control}.{chromosome}.annot.gz` annotation files. Preserve these exact annotations rather than substituting another cell-type panel.

```sh
python scripts/ldsc/stratified_ldsc/run_sldsc_v2.py \
  --python "$WF_LDSC_PYTHON" --ldsc "$PWD/data/ldsc_baseline/ldsc_cbiit_patched/ldsc.py" \
  --input-dir "$PWD/processed/ssgac_meta_v2/single_trait" \
  --output-dir "$PWD/processed/ssgac_meta_v2/stratified_ldsc" --dry-run

python scripts/ldsc/stratified_ldsc/run_sldsc_v2.py \
  --python "$WF_LDSC_PYTHON" --ldsc "$PWD/data/ldsc_baseline/ldsc_cbiit_patched/ldsc.py" \
  --input-dir "$PWD/processed/ssgac_meta_v2/single_trait" \
  --output-dir "$PWD/processed/ssgac_meta_v2/stratified_ldsc"

python scripts/ldsc/stratified_ldsc/plot_sldsc_v2.py \
  --input-dir "$PWD/processed/ssgac_meta_v2/stratified_ldsc" \
  --output-dir "$PWD/processed/ssgac_meta_v2/figures"
```

The default scope is EA and height, both direct and population effects. `--dry-run` checks the input layout and shows the jobs without fitting models. Compare the resulting enrichment estimates and standard errors with Figures S11–S12.

## 7. Univariate versus multivariate EA estimates: Figure S3

The same EA download contains both estimates needed for this comparison:

```sh
Rscript scripts/plots/compare_inv_var_meta_v2_ea.R \
  "$GENOMIC_SEM_META_V2_DIR/ea_meta_v2.sumstats.gz" \
  "$PWD/processed/ssgac_meta_v2/figures/ea_univariate_multivariate.jpg"
```

This plots finite `direct_Beta` and `direct_uni_Beta` pairs directly from the release. No additional GWAS input is required.

## Validation and interpretation

Retain local input checksums, tool revisions, reference versions, filtering counts, logs and outputs. Compare estimates and standard errors at the precision reported in the submitted workbook; compare the 34-trait matrix membership, 496-pair testing membership and the testing families exactly. A figure redrawn from the included workbook is a separate check, available through `workflows/reproduce.py redraw`.

The input mapping and field descriptions follow the December 2026 release documentation. Implementation checks use synthetic data, including the two-versus-three-trait covariance equivalence check. They do not constitute a new download and full empirical rerun of all 34 portal files.
