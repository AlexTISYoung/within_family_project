#!/usr/bin/bash
source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd)/config/paths.sh"
### Run the easyqc pipeline

reffile="${WF_RESULTS_ROOT}/reference_samples/income_ref/income_ref.sumstats.gz"

#################
# Minnesota twins
#################

python "${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py" \
    "${WF_DATA_ROOT}/minn_twins/public/latest/raw/sumstats/fgwas/sumstats/INCOME_chr*.sumstats.hdf5" \
    --outprefix "${WF_RESULTS_ROOT}/qc/minn_twins/income" \
    --ldsc-ref "$reffile" \
    --cptid \
    --effects "direct_averageparental" \
    --toest "direct_population" \
    --hwe "${WF_DATA_ROOT}/minn_twins/public/v1/raw/sumstats/fgwas/sumstats/snpstats/hardy.hwe"

# #####################
# # MOBA
# ##################

# python ${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py \
#     "${WF_DATA_ROOT}/moba/private/v1/raw/sumstats/hdf5/inc_chr*.sumstats.hdf5" \
#     --outprefix "${WF_RESULTS_ROOT}/qc/moba/income" \
#     --ldsc-ref "$reffile" \
#     --effects "direct_averageparental" \
#     --toest "direct_population"  \
#     --info "${WF_DATA_ROOT}/moba/public/latest/raw/sumstats/fgwas/snpqcstats/sampleQC/info.formatted.txt.gz" \
#     --hwe "${WF_DATA_ROOT}/moba/public/latest/raw/sumstats/fgwas/snpqcstats/sampleQC/hwe.formatted.txt.gz"

#########
# STR
#########

python "${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py" \
    "${WF_DATA_ROOT}/str/public/latest/raw/sumstats/fgwas/income/income_chr*.hdf5" \
    --outprefix "${WF_RESULTS_ROOT}/qc/str/income" \
    --ldsc-ref "$reffile" \
    --effects "direct_averageparental" \
    --toest "direct_population" \
    --bim_bp 3 --bim_a1 4 --bim_a2 5 \
    --info "${WF_DATA_ROOT}/str/public/latest/raw/sumstats/fgwas/SNPstats/info.txt.gz" \
    --hwe "${WF_DATA_ROOT}/str/public/latest/raw/sumstats/fgwas/SNPstats/hardy.txt.gz" \
    --rsid_readfrombim "${WF_DATA_ROOT}/str/public/latest/raw/sumstats/fgwas/SNPs/chr_*.bim,0,3,1, "

#####
# Finnish twins
#####

python "${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py" \
    "${WF_DATA_ROOT}/finn_twin/public/latest/raw/sumstats/fgwas/income.chr*.hdf5" \
    --outprefix "${WF_RESULTS_ROOT}/qc/ft/income" \
    --ldsc-ref "$reffile" \
    --effects "direct_averageparental" \
    --toest "direct_population" \
    --hwe "${WF_DATA_ROOT}/finn_twin/public/latest/raw/sumstats/fgwas/snpstats/hardy.hwe" \
    --info "${WF_DATA_ROOT}/finn_twin/public/latest/raw/sumstats/fgwas/snpstats/info.txt"

################
# iPSYCH
############

python "${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py" \
    "${WF_DATA_ROOT}/ipsych/public/latest/processed/sumstats/sumstats_wage_export_plinkfiltered.txt" \
    --outprefix "${WF_RESULTS_ROOT}/qc/ipsych/income" \
    --effects "direct_averageparental" \
    --toest "direct_population" \
    --cptid \
    --ldsc-ref "$reffile"

# ####################
# # ====== UKB ====== #
# ####################

# python ${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py \
#     "${WF_DATA_ROOT}/ukb/private/v3/processed/proj/within_family/sumstats/income/income.sumstats.gz" \
#     --outprefix "${WF_RESULTS_ROOT}/qc/ukb/income" \
#     --effects "direct_averageparental" \
#     --toest "direct_population" \
#     --bim_chromosome 99 \
#     --ldsc-ref "$reffile" \
#     --hwe "${WF_DATA_ROOT}/ukb/hapmap3/hwe/hwe.formatted" \
#     --info "${WF_DATA_ROOT}/ukb/orig/UKBv3/imputed_data/info.formatted"
