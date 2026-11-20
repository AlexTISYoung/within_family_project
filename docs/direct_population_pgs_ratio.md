# Direct/population PGI effect ratios

The submitted ratio is the coefficient of the same proband PGI in the two-generation model divided by its coefficient in the one-generation model. It is calculated separately for DGE and population weights. Supplementary Note sections 6.1–6.5 describe the covariance calculations, directional comparison and calibration simulations.

## Individual ratios

For continuous outcomes, write the two GLS estimators as `b_j = A_j y`, where `C_j = (X_j' V_j^-1 X_j)^-1` and `A_j = C_j X_j' V_j^-1`. The cross-model sampling covariance is `C_12 = A_1 V_2 A_2' = C_1 (V_1^-1 X_1)' X_2 C_2`. The calculation uses sparse GLS solves and each model's marginal coefficient variance. The population variance includes variation from the omitted parental contribution.

For direct coefficient `d`, population coefficient `p` and their cross-covariance `c`, the delta-method variance is `Var(d/p) = Var(d)/p² + d² Var(p)/p⁴ − 2dc/p³`. Both models use the same complete-case participants and score scaling. Zero denominators are undefined; weak denominators are flagged. The full model is fitted first to determine the complete-case sample.

The pinned snipar dependency supplies this calculation and the ratio/cross-covariance outputs. See [environment notes](../environments/README.md) for its exact commit. Ordinary coefficient files retain model-based standard errors; the additional `.direct_population_ratio.txt`, `.1_2.cross_vcov.txt` and `.direct_population.vcov.txt` files record the ratio and contributing covariance.

For ever-smoker, the ratio uses logistic proband log-odds coefficients. `logistic_direct_population_ratio.R` stacks family contributions to the two Laplace likelihoods, including the random-intercept standard deviation as a nuisance parameter. Centered family influences yield the joint covariance with the `G/(G−1)` correction. The fixed-effect block is used at the zero-variance boundary. Models must share observations, families and score scaling; the implementation checks likelihood and convergence agreement. Logistic noncollapsibility is retained in the interpretation of these specified coefficients.

## Paired comparison of weight sets

`compare_mcs_pgs_ratios.py` and `compare_logistic_pgs_ratios.R` order the four proband coefficients as `[δ_D, β_D, δ_P, β_P]`. The continuous comparison clusters stacked residual-score influences by connected components of the union of kinship and family covariance graphs. Ever-smoker uses the four models' family-level logistic influences. The gradient of `Δ = δ_D/β_D − δ_P/β_P` propagates the joint four-model covariance. The implementation sums squared projected component influences to avoid cancellation when the two ratios are similar.

The empirical hypothesis is `H0: r_D ≤ r_P` versus `HA: r_D > r_P`, with signed `z = Δ/SE(Δ)` and `P = 1 − Φ(z)`. `compile_mcs_pgs_ratio_comparisons.py` computes these directional P-values and Benjamini–Hochberg adjustment across exactly 13 PGIs. EA uses GCSE grades. Historical aggregate inputs with a two-sided `p` column are accepted, but P-values are recomputed from the signed difference and standard error. Extra historical sensitivity columns are not included in outputs.

The ratio standard errors used for this paired comparison come from its joint sandwich. They can differ from the individually fitted ratio standard errors displayed elsewhere in Table S11. Discovery-weight uncertainty is not included.

```sh
python scripts/fpgs/compile_mcs_pgs_ratio_comparisons.py \
  --results-root /path/to/paired-rerun --output /path/to/compiled-paired-results
```

Alternatively use `--comparisons /path/to/paired_ratio_comparisons.tsv` for a previously validated aggregate table. An optional `--metadata` file with `trait` and `n_eff_median_direct` columns checks the discovery effective-N threshold; the submitted 13-trait membership is always enforced.

## Manuscript significance summaries

`summarize_manuscript_pgi.py` reads the submitted or regenerated final Table S11 and keeps one same-trait outcome per eligible PGI. It performs separate BH corrections over 13 tests for positive DGE-PGI prediction (one-sided population coefficient), DGE-PGI average NTCs (two-sided), population-PGI average NTCs (two-sided), and the paired ratio comparison (one-sided).

```sh
python scripts/fpgs/summarize_manuscript_pgi.py \
  --workbook results/submitted/Tan_supplementary_tables_revision_Nov_20_2026.xlsx \
  --output /path/to/pgi-text-results
```

The submitted workbook gives 11 predictive DGE PGIs at FDR 5%; five nominal DGE-PGI NTCs, with only height surviving FDR; and five population-PGI NTCs at FDR. EA is the sole nominal paired-ratio comparison and none survives BH across 13. The helper exports every contributing estimate, test and adjusted P-value, with source basename/checksum provenance.

## Calibration and empirical reruns

The retained linear individual-ratio simulations use three scenarios, each with 4,000 datasets of 500 sibling pairs. The linear paired comparison uses two scenarios of 3,000 datasets. Note section 6.5 assesses paired-comparison null rejection at a **two-sided** 5% threshold; that calibration criterion remains explicitly separate from the empirical one-sided hypothesis.

```sh
PYTHONPATH=tools/snipar_latest python -m pytest -q tests/test_pgs_direct_population_ratio.py tests/test_paired_pgs_ratio_comparison.py tests/test_manuscript_pgi_summaries.py
python scripts/analysis/simulate_pgs_direct_population_ratio.py
python scripts/analysis/simulate_paired_pgs_ratio_comparison.py
Rscript scripts/analysis/simulate_logistic_pgs_direct_population_ratio.R --replicates 1000
Rscript scripts/analysis/simulate_paired_logistic_pgs_ratio.R --output /path/to/paired-logistic-calibration
Rscript tests/test_logistic_pgs_ratio_cli.R
```

A fresh run of the recovered paired logistic harness reproduced the submitted 98 valid samples out of 100, 94.90% coverage and 5.10% two-sided null rejection; two samples failed the numerical convergence guards. The paired logistic harness preserves seed 927 and the original initial 800-family numerical example before 100 null simulations of 500 families. `--checks-only` runs its numerical and score-order checks without the repeated simulations; `--seed`, `--families` and `--replicates` make deliberate departures from the submitted defaults explicit.

For an empirical rerun, [the PGI scoring workflow](pgi_workflow.md) produces the 13 PGIs for both weight sets. The retained MCS regression scripts then fit 17 eligible PGI/outcome combinations per weight set, including the additional EA/cognition outcomes. `compile_mcs_v2_pgi_validation.py` assembles 34 numerical rows from these model, individual-ratio and paired-ratio aggregates. Cannabis and extraversion remain label-only rows in Table S11. Phenotype/covariate definitions, authorized participant inputs and the final leave-MCS-out discovery manifest are required to reproduce the original fits; aggregate table parity alone does not establish those inputs.
