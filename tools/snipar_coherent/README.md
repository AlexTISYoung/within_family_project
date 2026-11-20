# Coherent replacement for snipar correlate.py

`correlate.py` is a standalone replacement command. It fits one positive
semidefinite (PSD) covariance matrix from the direct and NTC estimates and their
full per-SNP sampling covariance. All moments, correlations, and standard
deviation ratios come from that matrix and share the same SNPs and genomic
jackknife deletions. The existing `tools/snipar_latest` implementation is retained
for reproducibility; invoking the command below selects the new estimator.

## Run

From the project root, in an environment with NumPy, SciPy, and pandas:

```bash
python tools/snipar_coherent/correlate.py \
  'path/to/trait_chr@' results/trait \
  --chr_range 1-22 --ldscores 'path/to/chr@.l2.ldscore.gz' \
  --n_blocks 200 --save_delete

# A single text/gz file, with SNP L2 scores in another file:
python tools/snipar_coherent/correlate.py \
  trait.sumstats.gz results/trait --ldscores trait.l2.ldscore.gz

# Explicitly request no LD redundancy weighting:
python tools/snipar_coherent/correlate.py \
  trait.sumstats.gz results/trait --ld-weight none

python -m pytest -q tests/test_snipar_coherent.py
```

The positional arguments follow snipar's `sumstats out` convention. The input
may be an existing file or a prefix with `.sumstats.gz` appended. This replacement
reads supplied LD scores; compute them separately if only genotypes are available.
`--help` lists the supported options. It needs no compiled snipar extensions.

If Numba is installed, optional `fast_kernels.py` accelerates the same Gaussian
GLS equations with fused compiled loops. Otherwise the NumPy implementation is
used. The compiled path uses guarded small-matrix Cholesky calculations with
NumPy fallback for difficult matrices, bounded accumulation blocks, and
compensated objective summation. It does not change fitted weights, the PSD
constraint, stopping tolerance, deletion-specific scaling or jackknife refits.
The backend is recorded in fit diagnostics. Allow the first run time to compile
and cache these kernels before launching many parallel analyses.

## Input and effect definitions

The preferred input vector is **[direct, paternal NTC, maternal NTC]**, using:

```
direct_Beta direct_SE paternal_Beta paternal_SE maternal_Beta maternal_SE
r_direct_paternal r_direct_maternal r_paternal_maternal
```

For each SNP, diagonal sampling covariances are `SE**2` and off-diagonal entries
are `r * SE_i * SE_j`. The full matrix, including paternal–maternal sampling
covariance, is used. Average NTC is `(paternal + maternal)/2`; population is
`direct + average NTC`. Paternal and maternal effects are not assumed equal.

If only the average NTC is available, **[direct, average NTC]** uses:

```
direct_Beta direct_SE avg_NTC_Beta avg_NTC_SE r_direct_avg_NTC
```

`--mode auto` prefers complete parent-specific columns, then average NTC, then
direct/population columns. `--mode parental`, `average`, and `direct-population`
select the input explicitly. Auto mode detects column availability; if an input
contains entirely empty parental columns, explicitly select `--mode average`.
Direct/population input is transformed jointly to
`N=P-D`, including its sampling covariance; population is then derived from the
fitted matrix. When D/NTC input is supplied, redundant population columns do not
enter the fit. Native snipar sibling models should use the reported average NTC;
their average includes a sibling term, so a parental-only reconstruction is invalid.

SNP identifiers, chromosome, position and frequency are used for QC and genomic
ordering. The command accepts native snipar names and common aliases, excludes
incomplete effect vectors and invalid MAF/LD rows, and requires positive definite
sampling covariance matrices. It stops on materially invalid or singular sampling
covariances instead of replacing missing correlations with zero. Supply a
nonredundant basis: do not include population as a third independent component of
`[direct, average NTC]`. SNP IDs must be unique. The explicit option
`--duplicate-snps drop` excludes every row belonging to a duplicated summary-statistic
identifier and records the excluded IDs and row count. It never arbitrarily chooses
one copy. Inputs must already use consistent allele coding and phenotype units.

The default scale is per-allele, as in the existing correlate command. Optional
`--scale genotype-sd` multiplies each effect by `sqrt(2f(1-f))` and its sampling
covariance by `2f(1-f)` before fitting. This changes the target moment scale.

## Estimator and what “optimal” means

For SNP j let y_j be the observed effect vector, S_j its known sampling covariance,
and Σ the common signal covariance. Effects follow a zero-mean working model:

```
E[y_j y_j'] = Σ + S_j = Ω_j
m_j = vech(y_j y_j' - S_j)
V_j[(a,b),(c,d)] = Ω_j[a,c] Ω_j[b,d] + Ω_j[a,d] Ω_j[b,c]
```

`vech` uses NumPy upper-triangle order: DD, DN, NN in two dimensions, or
DD, DF, DM, FF, FM, MM for direct/paternal/maternal input. V is the **full**
Gaussian covariance of the products, from
[Isserlis' formula](https://doi.org/10.1093/biomet/12.1-2.134).
In particular, the variance of a squared effect is `2 * Ω[a,a]**2`;
weights proportional merely to `1/Ω[a,a]` are not optimal variance weights.

With w_j = 1/LDscore_j (or 1 when disabled), each feasible GLS step forms:

```
I = sum_j w_j V_j^-1
h = sum_j w_j V_j^-1 m_j
minimize  0.5 * theta' I theta - theta' h
subject to  Σ(theta) >= 0
```

The PSD constraint is solved in the **information metric**, not by simply
clipping eigenvalues of the final unconstrained estimate. Weights are recomputed
from the current covariance. These are constrained Fisher-scoring steps for the
Gaussian composite objective

```
0.5 * sum_j w_j [ logdet(Σ + S_j) + y_j' (Σ + S_j)^-1 y_j ].
```

Backtracking makes the objective nonincreasing. The fit must satisfy a relative
constrained-score step tolerance; failure raises an error. Numerical scaling
handles small GWAS variances. Computation is chunked and only small information
matrices are accumulated. This seeks a converged constrained score solution;
the heteroskedastic covariance likelihood need not be globally convex.

The product weights are optimal for linear unbiased moment equations under the
common-covariance Gaussian working model; fitted weights and a PSD constraint
do not confer finite-sample unbiasedness or universal optimality. Under independent
Gaussian SNPs and equal redundancy weights, the interior score is the usual
efficient Gaussian covariance score. A scalar inverse LD score is a redundancy
approximation, **not** a full inter-SNP covariance model or proof of global
efficiency with LD. The analysis estimates marginal SNP-effect moments, not an
LDSC regression slope, LD-deconvolved heritability, or stratification correction.

Under non-Gaussian effects, the Gaussian product covariance is a working weight;
the block jackknife allows departures in fourth moments and within-block dependence.
If true covariance systematically varies with SNP precision/annotations/LD,
the fit is a model-dependent weighted projection, not generally an unbiased
arithmetic finite-panel covariance. Sampling S_j must be calibrated: an error in
S_j also changes the subtracted noise term. Its estimation uncertainty is not
included. The target uses uncentered second moments under the zero-mean effect
convention; empirically centering allele-coded effects would change the estimator.

## Outputs and uncertainty

For the expanded covariance C of **[D, N, P]**, exactly:

```
Var(P) = Var(D) + 2 Cov(D,N) + Var(N)
Cov(D,P) = Var(D) + Cov(D,N)
Cov(N,P) = Cov(D,N) + Var(N)
```

The requested correlations are `Cov(D,P)/sqrt(Var(D)Var(P))` and
`Cov(D,N)/sqrt(Var(D)Var(N))`. A name such as
`sqrt_var_ratio_direct_population` means **sqrt[Var(D)/Var(P)]**. All three
pairwise SD ratios and their reciprocals are emitted with explicit names.

Files use the output prefix:

| Suffix | Contents |
| --- | --- |
| `_corrs.txt` | Six expanded D/N/P moments, two correlations, six directed SD ratios; `correlation est SE` columns |
| `_moments.tsv` | Nonredundant input-basis moments and their SEs |
| `_covariance.tsv` | Coherent D/N/P signal covariance (necessarily singular since P=D+N) |
| `_basis_covariance.tsv` | Fitted direct/NTC signal covariance |
| `_moment_sampling_covariance.tsv` | Joint jackknife covariance of input-basis moments |
| `_metric_sampling_covariance.tsv` | Joint jackknife covariance of expanded moments and nonlinear outputs |
| `_common_weight_moments.tsv` | Diagnostic raw moments using one scalar inverse-LD weight for every entry, with SEs |
| `_common_weight_covariance.tsv` | Diagnostic common-weight matrix, without a PSD constraint |
| `_common_weight_moment_sampling_covariance.tsv` | Joint jackknife covariance of the common-weight diagnostic moments |
| `_diagnostics.json` | Filtering, convergence, blocks, boundary and undefined-output diagnostics |
| `_delete.txt`, `_moment_delete.tsv` | Metric and moment deletions when `--save_delete` is set |

Legacy regression/residual-variance rows are not part of the requested outputs;
the output schema therefore extends/revises the original correlate schema.

The common-weight diagnostic implements the distinct finite-panel target
highlighted in `FGWAS_AGENT_CONTEXT.md`: `sum_j w_j (y_j y_j' - S_j) / sum_j w_j`
with the **same scalar weights** for every entry. Its block deletions renormalize
those weights on the retained panel. It is unbiased for that weighted finite-panel
second moment conditional on calibrated S and fixed weights/selection, but can
be indefinite because of sampling variation. It is exported without projection
and flagged if non-PSD. Compare these raw moments to the optimal model-based fit
before interpreting precision-weighting changes biologically. Algebraic closure
of the primary fit alone does not prove equality to this finite-panel target.

The default `--jackknife refit` refits weights and the PSD constraint in each
genomic deletion, then recomputes every derived output. With B blocks, the
reported joint sampling covariance is

```
(B-1)/B * sum_b (t_minus_b - mean(t_minus)) (t_minus_b - mean(t_minus))'.
```

The full-sample fit is the point estimate; delete replicates are used for SEs,
not to replace it with a potentially incoherent bias correction. By default,
blocks are contiguous, approximately equal SNP counts after genomic sorting;
choose enough blocks to cover the genome while making them wider than local LD.
An explicit block column can supply prespecified genomic blocks. Highly unequal
blocks produce a diagnostic because the ordinary equal-block formula can then
be poorly calibrated.

`--jackknife frozen` is an explicit faster approximation: product weights from
the full fit are retained and block information totals are subtracted. It still
resolves the PSD constraint per deletion but does not refit the weights.
Full refitting is recommended for final inference.

Correlations require both variances to be positive; ratios require a positive
denominator. If a required full fit or deletion is undefined, the corresponding
SE is NA, with no dropping of invalid deletions. Full-basis and deletion-fit
boundaries are recorded in the fit diagnostics. The review workbook and figure
use only singularity of the full-sample direct/average-NTC covariance for the
displayed flag.
At a zero variance or perfect-correlation boundary, ordinary jackknife/Wald
inference is nonregular: the emitted SE is descriptive, not a calibrated normal
confidence interval. If the entire covariance is zero in every deletion, even
moment SEs can be zero; this is a constrained boundary result and does not imply
precise variance estimation. See also
[Shaw and Geyer (1997)](https://doi.org/10.1093/biomet/84.1.95) on constrained
covariance estimation.

## Python API

```python
from tools.snipar_coherent.estimator import fit_coherent

# effects: n x 2 [D,N], or n x 3 [D,paternal NTC,maternal NTC]
# sampling_covariance: n x p x p, in exactly the same basis and units
result = fit_coherent(effects, sampling_covariance, ldscores=ld,
                      n_blocks=200, jackknife="refit")
covariance = result["covariance"]
moments, moment_se = result["moments"], result["moment_se"]
estimates = dict(zip(result["metric_names"], result["estimates"]))
standard_errors = dict(zip(result["metric_names"], result["se"]))
```

Rows passed directly to the API must already be ordered genomically, unless
`blocks=` supplies prespecified block membership. It accepts complete finite
vectors; file filtering is the CLI's responsibility.
