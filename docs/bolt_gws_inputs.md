# Independent UKB BOLT and GWS inputs

The 12 files in [the input manifest](../config/bolt_gws_inputs.json) are the eight independent UKB BOLT population GWAS files used for the genome-wide comparisons and the four fixed, harmonized lead-SNP tables used for Figure 2 and Supplementary Figure 5. The [supporting input manifest](../config/supporting_inputs.json) lists 33 fixed reference files, including the 22 chromosome LD-score files. Each manifest entry records the expected byte count and SHA-256. Download all of them from the [Cloudflare R2 release](https://pub-41ed9b516d984b629d91877ed37bc766.r2.dev/README.txt) into `data/bolt_gws/` with:

```sh
python3 scripts/analysis/acquire_supporting_inputs.py --directory "$PWD/data/bolt_gws"
```

The helper downloads only missing files and checks every byte before installing them. It uses retryable byte-range requests for files larger than 16 MiB. Rerun after a connection error; completed files are reused. The R2.dev endpoint is rate-limited by Cloudflare. If you already have these files, run `--check-only` to verify their identities.

To check only the 12 BOLT/GWS files in an existing copy, run this from the repository root:

```sh
python3 - <<'PY'
import hashlib, json
from pathlib import Path

root = Path("data/bolt_gws")
for item in json.loads(Path("config/bolt_gws_inputs.json").read_text())["files"]:
    path = root / item["path"]
    digest = hashlib.sha256()
    with path.open("rb") as source:
        for block in iter(lambda: source.read(8 * 1024 * 1024), b""):
            digest.update(block)
    assert path.stat().st_size == item["bytes"], path
    assert digest.hexdigest() == item["sha256"], path
    print("Verified", item["path"])
PY
```

The eight BOLT files belong to the independent unrelated white British UKB analysis used by the manuscript. They have `SNP`, `CHR`, `BP`, `ALLELE1`, `ALLELE0`, `BETA` and `SE` columns. The companion non-unified meta-analysis inputs and the 22 original chromosome LD-score files are described in the [additional inputs guide](additional_meta_inputs.md). From the repository root, run the genome-wide comparison with:

```sh
python3 scripts/analysis/run_bolt_coherent.py \
  --project-root "$PWD" \
  --meta-root "$PWD/data/additional_meta/old_finn_ukb" \
  --bolt-dir "$PWD/data/bolt_gws/bolt" \
  --ld-dir "$PWD/data/bolt_gws/reference/coherent_ldscores" \
  --output "$PWD/processed/bolt_reproduction"
```

The helper also places the [reference package](additional_meta_inputs.md) under `data/bolt_gws/reference/`. The runner fits the eight manuscript traits. Its original disjoint-sample claim for the ever-smoker comparison requires further provenance beyond the input file path.

The four GWS tables are fixed harmonized inputs for the submitted lead sets. They contain 2,979 height, 689 BMI, 2,780 educational attainment and 75 neuroticism SNPs. The external BOLT `BETA` and `SE` values in these tables are already aligned and scaled. Run the saved lead-set analysis directly:

```sh
python3 gws_comparison/run_gws_coherent.py \
  --input-dir "$PWD/data/bolt_gws/gws" \
  --output "$PWD/processed/gws_reproduction"
```

The original discovery citation, clumping and merge/scaling provenance have some unresolved details documented in [the reproduction notes](reproduction_gaps.md). The fixed GWS tables reproduce the downstream comparison without rebuilding their discovery selection. The SNP-only lists in the reference package record both the clumped and retained lead IDs.
