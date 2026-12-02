# Analysis environments

These files document dependencies without claiming to recover the original manuscript environment.

* `requirements-analysis.txt` lists packages directly used by retained analysis and plotting code. It is an unpinned dependency inventory, not a tested lockfile.
* `requirements-snipar.txt` lists additional packages used by the pinned snipar source. Follow its build requirements in a compatible separate environment.
* `dependencies.json` records external tools, the snipar commit and R dependencies with source evidence.
* `observed_environment.json` records packages found on the audit machine on 20 November 2026. Missing values mean not installed in that inspected runtime. These observations do not identify the environment used to generate submitted results.

Keep LDSC, PRS-CS, snipar and R environments separate when their dependencies require it. The retained PRS-CS pipeline expects the historical API including `scipy.random`; compatibility must be checked against the chosen PRS-CS revision. The original PRS-CS and primary LDSC source commits and Python package environment remain to be recovered. The separately inspected baselineLD/S-LDSC implementation is pinned below. Do not infer manuscript versions from current installed packages.

The manuscript reports LDSC 1.0.0, GenomicSEM 0.0.5 and PLINK 1.9. The snipar source is pinned to commit `0615057abaca1aa9d2882239fdf671079dc24576` from `https://github.com/AlexTISYoung/snipar`, expected at the ignored path `tools/snipar_latest`. Its package metadata reports 0.0.23, which by itself does not identify the revised methods. The exact commit is the relevant pin. The audit verified the local checkout and clean working tree, not remote availability of that commit.

R package versions recorded as observed are useful diagnostic context; they do not substitute for an `renv.lock` from the analysis run. The cross-mate repository owns its Stan/brms/lavaan environment separately.

## Pinned baselineLD and S-LDSC implementation

The baselineLD and functional-enrichment runners were inspected against [CBIIT/ldsc commit `6c673952cee74bd5c57aef1555a03b1c015399a0`](https://github.com/CBIIT/ldsc/commit/6c673952cee74bd5c57aef1555a03b1c015399a0), whose public availability was verified on 2 December 2026. The local compatibility changes are recorded in [ldsc_compat.patch](ldsc_compat.patch), with upstream/patched source hashes and the patch SHA256 in [ldsc_compatibility.json](ldsc_compatibility.json). This identifies the observed baselineLD/S-LDSC implementation; it does not establish the environment for every original LDSC analysis.

From the manuscript repository root, obtain and prepare that source in the ignored location expected by the runners:

```sh
git clone https://github.com/CBIIT/ldsc.git data/ldsc_baseline/ldsc_cbiit_patched
git -C data/ldsc_baseline/ldsc_cbiit_patched checkout --detach 6c673952cee74bd5c57aef1555a03b1c015399a0
python scripts/release/prepare_ldsc.py data/ldsc_baseline/ldsc_cbiit_patched --apply
```

The helper verifies the exact commit, original files and patch hash before applying changes. It checks the patched file hashes afterward and refuses unrelated local changes. Run it again without `--apply` for verification. It does not install dependencies; use a Python environment compatible with this revision and pass its interpreter through `WF_LDSC_PYTHON`, `--python`, and the runner's `--ldsc`/`--ldsc-py` options as appropriate. GenomicSEM's R `ldsc()` is a separate implementation and does not use this patch.

The patch fixes compressed-file parsing and annotation-prefix chromosome discovery. Its `LDSC_TOTAL_H2_ONLY=1` switch returns after estimation/logging and skips annotation-overlap reporting; the baseline total-heritability runner sets that switch. The S-LDSC runner removes it because enrichment results and delete estimates require complete annotation processing. Substituting an unpatched implementation is not the validated setup: it may fail on compressed files or annotations, and the total-h2 switch may be ignored.

S-LDSC needs the full baselineLD and Cahoy annotation files, LD-score and SNP-count files, EUR allele frequencies and regression LD weights. The S-LDSC preflight checks the required annotation, score/count, frequency and weight files across all 22 autosomes. Main meta-analysis summary statistics alone do not supply these references.

An optional synthetic check of the no-reference GenomicSEM route is available with `Rscript tests/test_genomic_sem_reference_equivalence.R`. It compares two-trait direct/population fits against the corresponding submatrices of three-trait fits with full and reduced reference SNP coverage. GenomicSEM 0.0.5 produced zero numerical differences in S, V and the intercept matrix in this check.
