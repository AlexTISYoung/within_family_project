# Additional covariance and PGI inputs

The [input manifest](../config/additional_meta_inputs.json) identifies 43 additional compressed meta-analysis files (59,721,225,826 bytes, about 59.7 GB) and two conditional aliases from the [SSGAC main release](https://thessgac.com/papers/18). These files remain outside Git. The variants serve different analyses:

| Variant | Additional files | Conditional SSGAC alias | Analysis |
|---|---:|---|---|
| `old_finn_ukb` | 31 | ADHD | All 32 submitted genome-wide covariance traits |
| `nomcs` | 12 | EA | All 13 leave-MCS-out PGI discovery traits |

The three FinnGen-only alternate inputs for alcohol use disorder, COPD and hypertension are included. They are single-cohort meta-analysis outputs for these specific analyses; other contributing-cohort GWAS files are not part of this distribution. The main `meta_v2` release is not a general substitute for either additional variant.

The `old_finn_ukb` variant uses the non-unified FinnGen and UKB covariance inputs. Recovered `nomcs` configurations omit MCS; for depressive symptoms, another contributor also differs from the main configuration, so this input cannot be reconstructed by simply dropping MCS from the main release. Current no-MCS configurations and historical PGI launchers were recovered, but original meta-generation execution logs and checksummed creation manifests were not located. The manifest records hashes of recovered files; identity checks do not independently prove historical cohort composition.

The independent UKB BOLT and GWS comparisons use a separate [input guide](bolt_gws_inputs.md).

## Acquire or check the files

Run from the repository root with Python 3.9 or later; the helper uses only the standard library. Choose a local input directory with enough space:

```sh
export WF_ADDITIONAL_META_DIR="$PWD/data/additional_meta"
```

The required layout is:

```text
additional_meta/
  old_finn_ukb/<trait>/meta_v2_old_finn_ukb.sumstats.gz
  nomcs/<trait>/meta_v2_nomcs.sumstats.gz
```

The additional files are hosted on Cloudflare R2 at `https://pub-41ed9b516d984b629d91877ed37bc766.r2.dev/`. Set `WF_ADDITIONAL_META_BASE_URL` to that address. Each large input is distributed as consecutive objects of at most 250,000,000 bytes at `parts/<manifest path>.part00000`, `part00001`, and so on. The helper downloads and joins these parts, then checks the original file's full byte count and SHA-256 before installing it. The manifest's `part_bytes` determines the layout. The R2.dev address is Cloudflare's rate-limited public development endpoint; keep a verified local copy after downloading it.

Download `tan_2024_educational_attainment.gz` and `tan_2024_adhd.gz` from the December 2026 SSGAC release into `data/ssgac_downloads/`. The expected decompressed-content identities were established against the recovered analysis inputs, **not against freshly downloaded distribution copies**. The helper must verify each downloaded file before treating it as EA `nomcs` or ADHD `old_finn_ukb`. It does not assume that matching filenames imply matching data.

For existing local additional files, validate everything before making aliases:

```sh
python3 scripts/analysis/acquire_additional_meta_inputs.py \
  --directory "$WF_ADDITIONAL_META_DIR" \
  --portal-dir "$PWD/data/ssgac_downloads" --check-only

python3 scripts/analysis/acquire_additional_meta_inputs.py \
  --directory "$WF_ADDITIONAL_META_DIR" \
  --portal-dir "$PWD/data/ssgac_downloads"
```

Alternatively, download missing additional files from Cloudflare and create verified aliases:

```sh
export WF_ADDITIONAL_META_BASE_URL="https://pub-41ed9b516d984b629d91877ed37bc766.r2.dev/"
python3 scripts/analysis/acquire_additional_meta_inputs.py \
  --directory "$WF_ADDITIONAL_META_DIR" \
  --base-url "$WF_ADDITIONAL_META_BASE_URL" \
  --portal-dir "$PWD/data/ssgac_downloads"
```

The helper verifies compressed byte counts and SHA-256 hashes for additional files. For aliases, it streams the entire decompressed text, checks the byte count and SHA-256, and creates relative symbolic links. Keep the SSGAC downloads in place. Verification reads every byte, so online-only cloud files will materialize locally; use a materialized directory to avoid repeated cloud downloads. A mismatch stops the command; an existing differing file is never replaced. Downloads are installed only after verification. Each R2 part is fetched in 16 MiB byte ranges with retries. Completed parts are retained in a hidden `.partial` file and checked against their individual SHA-256 hashes on restart, so interrupted downloads resume at the next part. Checksums identify the expected bytes but do not constitute a new scientific validation of their contents. Cloudflare may throttle a large download; rerun the same command after a connection error.

Use `--variant old_finn_ukb` or `--variant nomcs` to select one analysis, and `--traits height bmi` for a smaller check. A trait selection must belong to the selected variant. Once aliases are installed, verify the complete input directory without the portal option:

```sh
python3 scripts/analysis/acquire_additional_meta_inputs.py \
  --directory "$WF_ADDITIONAL_META_DIR" --check-only
```

## Run the available covariance subset

Write the 32-trait covariance configuration from the manifest:

```sh
mkdir -p processed/additional_meta
python3 - <<'PY'
import json
from pathlib import Path
manifest = json.loads(Path("config/additional_meta_inputs.json").read_text())
Path("processed/additional_meta/covariance_traits.json").write_text(
    json.dumps({"phenotypes": manifest["covariance"]["traits"]}, indent=2) + "\n")
PY
```

Install the analysis dependencies in [the environment notes](../environments/README.md). Set `WF_COVARIANCE_LD_DIR` to `reference/coherent_ldscores/` in the accompanying reference package. It contains the 22 original chromosome LD-score files used in the submitted fits. The package also supplies fixed GWS lead-SNP lists and the published Howe supplementary workbook. See `reference/README.txt` for their uses and `reference/FILE_MANIFEST.json` for file hashes. Use a fresh output directory:

```sh
: "${WF_COVARIANCE_LD_DIR:?Set this to the original chromosome LD-score directory}"
python scripts/analysis/run_snipar_coherent_empirical.py \
  --meta-root "$WF_ADDITIONAL_META_DIR/old_finn_ukb" \
  --traits processed/additional_meta/covariance_traits.json \
  --ld-dir "$WF_COVARIANCE_LD_DIR" \
  --average-basis-traits aud copd hypertension income \
  --workers 1 \
  --output processed/additional_meta/covariance_fits
```

Alcohol use disorder, COPD, hypertension and individual income require the native direct/average-NTC basis: the original parent-specific columns did not provide a usable complete vector. Their completed manuscript fits used `--mode average`. The runner's `--average-basis-traits` default is empty, so the explicit flag above is necessary. If you restrict `--traits`, include only average-basis traits that remain selected; omit this flag when none remain.

Without `--cohort-manifest-dir`, the runner records missing cohort manifests and fits the supplied aggregates. Check every trait's `run_status.json`, diagnostics, convergence and saved outputs before comparing estimates. A successful process exit alone does not establish numerical agreement with the submitted results.

## Run PGI discovery and scoring

Follow [the PGI workflow](pgi_workflow.md). Set each `sumstats` entry in a local copy of [pgi.example.json](../config/pgi.example.json) to `$WF_ADDITIONAL_META_DIR/nomcs/<trait>/meta_v2_nomcs.sumstats.gz`, expanding the environment variable to an actual path in JSON. Include the verified EA alias. Record this manifest's identifier and hash in `discovery_provenance`, together with the remaining historical provenance limitation.

```sh
python3 workflows/pgi.py --config config/pgi.local.json --stage weights --validate
python3 workflows/pgi.py --config config/pgi.local.json --stage weights
```

PRS-CS reference files and the configured tool environments are still needed for weights. MCS genotypes, imputed parental genotypes and downstream phenotype/covariate inputs remain restricted and are required for scoring and validation. Keep all downloaded and generated GWAS statistics outside the Git release.
