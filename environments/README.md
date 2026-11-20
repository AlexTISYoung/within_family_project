# Analysis environments

These files document dependencies without claiming to recover the original manuscript environment.

* `requirements-analysis.txt` lists packages directly used by retained analysis and plotting code. It is an unpinned dependency inventory, not a tested lockfile.
* `requirements-snipar.txt` lists additional packages used by the pinned snipar source. Follow its build requirements in a compatible separate environment.
* `dependencies.json` records external tools, the snipar commit and R dependencies with source evidence.
* `observed_environment.json` records packages found on the audit machine on 20 November 2026. Missing values mean not installed in that inspected runtime. These observations do not identify the environment used to generate submitted results.

Keep LDSC, PRS-CS, snipar and R environments separate when their dependencies require it. The retained PRS-CS pipeline expects the historical API including `scipy.random`; compatibility must be checked against the chosen PRS-CS revision. Exact PRS-CS and LDSC source commits and the original Python package environment remain to be recovered. Do not infer manuscript versions from current installed packages.

The manuscript reports LDSC 1.0.0, GenomicSEM 0.0.5 and PLINK 1.9. The snipar source is pinned to commit `0615057abaca1aa9d2882239fdf671079dc24576` from `https://github.com/AlexTISYoung/snipar`, expected at the ignored path `tools/snipar_latest`. Its package metadata reports 0.0.23, which by itself does not identify the revised methods. The exact commit is the relevant pin. The audit verified the local checkout and clean working tree, not remote availability of that commit.

R package versions recorded as observed are useful diagnostic context; they do not substitute for an `renv.lock` from the analysis run. The cross-mate repository owns its Stan/brms/lavaan environment separately.
