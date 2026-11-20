#!/usr/bin/bash
source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd)/config/paths.sh"

### add n column and munge bbj sumstats

ldsc_path="${WF_TOOLS_ROOT}/ldsc/ldsc"

## add n column
python "${WF_PROJECT_ROOT}/scripts/ckb/bbj_ref_add_n.py"

## munge

# Select the configured LDSC Python environment
ldsc_python="${WF_LDSC_PYTHON:-python}"

# munge bbj sumstats

for pheno in "bmi" "height" "bpd" "bps"
do

    echo ${pheno}

    ldsc_ref="${WF_RESULTS_ROOT}/reference_samples/bbj_ref/${pheno}_ref/${pheno}_ref_with_n.txt.gz"
    ref_out="${WF_RESULTS_ROOT}/reference_samples/bbj_ref/${pheno}_ref/${pheno}_ref"

    "${ldsc_python}" "${ldsc_path}/munge_sumstats.py" \
        --sumstats ${ldsc_ref} \
        --out ${ref_out} \
        --signed-sumstats BETA,0 --a1 ALLELE1 --a2 ALLELE0 --p P_BOLT_LMM_INF

done