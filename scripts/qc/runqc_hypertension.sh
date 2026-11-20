#!/usr/bin/bash
source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd)/config/paths.sh"
### Run the easyqc pipeline

reffile="${WF_RESULTS_ROOT}/reference_samples/bps_ref/bps_ref.sumstats.gz"

############
# Finn Gen
############

## 6/19/2023 : This data will hopefully be moved from private to public, and it's likely OK to use it this way, but this is an issue that does need to be resolved in a more permanent way. This code / paradigm shouldn't be copy-pasted or used elsewhere as-is

python "${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py" \
    "${WF_DATA_ROOT}/finngen/private/v1/processed/sumstats/hypertension.sumstats.txt" \
    --outprefix "${WF_RESULTS_ROOT}/qc/finngen/hypertension" \
    --effects "direct_averageparental" \
    --ldsc-ref $reffile \
    --info "${WF_DATA_ROOT}/finngen/private/v1/processed/sumstats/qc.txt" \
    --toest "direct_population" \
    --binary
