#!/usr/bin/bash
source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd)/config/paths.sh"
### Run the easyqc pipeline
reffile="${WF_RESULTS_ROOT}/reference_samples/nearsight_ref/nearsight_ref.sumstats.gz"

# #####################
# ## ====== EB ====== #
# #####################

# python ${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py \
#     "${WF_DATA_ROOT}/estonian_biobank/public/latest/raw/sumstats/fgwas/newresults/nearsightedness_usual_ext/nearsightedness_usual_chr*_results.sumstats.hdf5" \
#     --outprefix "${WF_RESULTS_ROOT}/qc/estonian_biobank/nearsight" \
#     --ldsc-ref "$reffile" \
#     --toest "direct_paternal_maternal_averageparental_population" \
#     --hwe "${WF_DATA_ROOT}/estonian_biobank/public/latest/raw/sumstats/fgwas/HWE/chr*.hwe" \
#     --info "${WF_DATA_ROOT}/estonian_biobank/public/latest/raw/sumstats/fgwas/ImputationQuality_formatted.TXT" \
#     --binary

# #####################
# # ====== UKB ====== #
# #####################

# python ${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py \
#     "${WF_DATA_ROOT}/ukb/private/v3/processed/proj/within_family/sumstats/NEARSIGHTED/NEARSIGHTED.sumstats.gz" \
#     --outprefix "${WF_RESULTS_ROOT}/qc/ukb/nearsight" \
#     --effects "direct_averageparental" \
#     --toest "direct_population" \
#     --bim_chromosome 99 \
#     --ldsc-ref "$reffile" \
#     --hwe "${WF_DATA_ROOT}/ukb/hapmap3/hwe/hwe.formatted" \
#     --info "${WF_DATA_ROOT}/ukb/orig/UKBv3/imputed_data/info.formatted" \
#     --binary

###############
## iPSYCH
###########

python "${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py" \
    "${WF_DATA_ROOT}/ipsych/public/latest/processed/sumstats/sumstats_nearsightedness_export_plinkfiltered.txt" \
    --outprefix "${WF_RESULTS_ROOT}/qc/ipsych/nearsight" \
    --effects "direct_averageparental" \
    --toest "direct_population" \
    --ldsc-ref "$reffile" \
    --cptid \
    --binary
