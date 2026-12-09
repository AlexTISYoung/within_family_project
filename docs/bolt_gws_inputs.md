# Independent UKB BOLT and GWS inputs

The 12 files in [the input manifest](../config/bolt_gws_inputs.json) are the eight independent UKB BOLT population GWAS files used for the genome-wide comparisons and the four fixed, harmonized lead-SNP tables used for Figure 2 and Supplementary Figure 5. Each manifest entry records the expected byte count and SHA-256. Download them into `data/bolt_gws/` using the same relative paths shown in the manifest. The public download host will be added after the upload is verified.

Run this checksum check from the repository root once all 12 files are present:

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

Place the [reference package](additional_meta_inputs.md) under `data/bolt_gws/reference/`, or change `--ld-dir` to its local location. The runner fits the eight manuscript traits. Its original disjoint-sample claim for the ever-smoker comparison requires further provenance beyond the input file path.

The four GWS tables are fixed harmonized inputs for the submitted lead sets. They contain 2,979 height, 689 BMI, 2,780 educational attainment and 75 neuroticism SNPs. The external BOLT `BETA` and `SE` values in these tables are already aligned and scaled. Run the saved lead-set analysis directly:

```sh
python3 gws_comparison/run_gws_coherent.py \
  --input-dir "$PWD/data/bolt_gws/gws" \
  --output "$PWD/processed/gws_reproduction"
```

The original discovery citation, clumping and merge/scaling provenance have some unresolved details documented in [the reproduction notes](reproduction_gaps.md). The fixed GWS tables reproduce the downstream comparison without rebuilding their discovery selection. The SNP-only lists in the reference package record both the clumped and retained lead IDs.
