#!/usr/bin/bash
source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd)/config/paths.sh"
reffile="${WF_RESULTS_ROOT}/reference_samples/morningpersion_ref/morningperson_ref.sumstats.gz"

# #############
# # Dutch Twin
# #############

# python ${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py \
#     "${WF_DATA_ROOT}/dutch_twin/public/latest/raw/sumstats/fgwas/MorningP/NTR_MorningP_CHR*.sumstats.hdf5" \
#     --outprefix "${WF_RESULTS_ROOT}/qc/dutch_twin/morningperson" \
#     --ldsc-ref "$reffile" \
#     --toest "direct_paternal_maternal_averageparental_population" \
#     --cptid \
#     --info "${WF_DATA_ROOT}/dutch_twin/public/latest/raw/sumstats/fgwas/Info/info.txt.gz" \
#     --hwe "${WF_DATA_ROOT}/dutch_twin/public/latest/raw/sumstats/fgwas/Info/hwe.txt.gz" \
#     --binary

#####################
# ====== UKB ====== #
#####################

python "${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py" \
    "${WF_DATA_ROOT}/ukb/private/v3/processed/proj/within_family/sumstats/morning.person/morning.person.sumstats.gz" \
    --outprefix "${WF_RESULTS_ROOT}/qc/ukb/morningperson" \
    --effects "direct_averageparental" \
    --toest "direct_population" \
    --bim_chromosome 99 \
    --ldsc-ref "$reffile" \
    --hwe "${WF_DATA_ROOT}/ukb/hapmap3/hwe/hwe.formatted" \
    --info "${WF_DATA_ROOT}/ukb/orig/UKBv3/imputed_data/info.formatted" \
    --binary
