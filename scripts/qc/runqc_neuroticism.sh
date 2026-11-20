#!/usr/bin/bash
source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd)/config/paths.sh"
### Run the easyqc pipeline

reffile="${WF_RESULTS_ROOT}/reference_samples/neuroticism_ref/neuroticism_ref.sumstats.gz"

#################
# Minnesota twins
#################

python "${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py" \
    "${WF_DATA_ROOT}/minn_twins/public/latest/raw/sumstats/fgwas/sumstats/STRESS_chr*.sumstats.hdf5" \
    --outprefix "${WF_RESULTS_ROOT}/qc/minn_twins/neuroticism" \
    --ldsc-ref "$reffile" \
    --cptid \
    --effects "direct_averageparental" \
    --toest "direct_population" \
    --hwe "${WF_DATA_ROOT}/minn_twins/public/v1/raw/sumstats/fgwas/sumstats/snpstats/hardy.hwe"


# # #################
# # # hunt
# # #################

# python ${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py \
#     "${WF_DATA_ROOT}/hunt/public/latest/raw/sumstats/fgwas/neuroticism/neuroticism_chr*.sumstats.hdf5" \
#     --outprefix "${WF_RESULTS_ROOT}/qc/hunt/neuroticism" \
#     --ldsc-ref "$reffile" \
#     --toest "direct_paternal_maternal_averageparental_population" \
#     --rsid_readfrombim "${WF_DATA_ROOT}/hunt/public/latest/raw/sumstats/fgwas/bimfiles/Eduhunt_results_chr*.bim,0,2,1, " \
#     --info "${WF_DATA_ROOT}/hunt/public/latest/raw/sumstats/fgwas/snpstats/info.formatted.gz" \
#     --hwe "${WF_DATA_ROOT}/hunt/public/latest/raw/sumstats/fgwas/snpstats/hwe.formatted.gz"

# #####
# # Finnish twins
# #####

# python ${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py \
#     "${WF_DATA_ROOT}/finn_twin/public/latest/raw/sumstats/fgwas/neuroticism.chr*.hdf5" \
#     --outprefix "${WF_RESULTS_ROOT}/qc/ft/neuroticism" \
#     --ldsc-ref "$reffile" \
#     --effects "direct_averageparental" \
#     --toest "direct_population" \
#     --hwe "${WF_DATA_ROOT}/finn_twin/public/latest/raw/sumstats/fgwas/snpstats/hardy.hwe" \
#     --info "${WF_DATA_ROOT}/finn_twin/public/latest/raw/sumstats/fgwas/snpstats/info.txt"

# # #############
# # # Dutch Twins
# # #############

# python ${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py \
#     "${WF_DATA_ROOT}/dutch_twin/public/latest/raw/sumstats/fgwas/Neuroticism/NTR_Neuroticism_CHR*.sumstats.hdf5" \
#     --outprefix "${WF_RESULTS_ROOT}/qc/dutch_twin/neuroticism" \
#     --ldsc-ref "$reffile" \
#     --toest "direct_paternal_maternal_averageparental_population" \
#     --cptid \
#     --info "${WF_DATA_ROOT}/dutch_twin/public/latest/raw/sumstats/fgwas/Info/info.txt.gz" \
#     --hwe "${WF_DATA_ROOT}/dutch_twin/public/latest/raw/sumstats/fgwas/Info/hwe.txt.gz"

# #####################
# # ====== UKB ====== #
# #####################

# python ${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py \
#     "${WF_DATA_ROOT}/ukb/private/v3/processed/proj/within_family/sumstats/Neuroticism/Neuroticism.sumstats.gz" \
#     --outprefix "${WF_RESULTS_ROOT}/qc/ukb/neuroticism" \
#     --effects "direct_averageparental" \
#     --toest "direct_population" \
#     --bim_chromosome 99 \
#     --ldsc-ref "$reffile" \
#     --hwe "${WF_DATA_ROOT}/ukb/hapmap3/hwe/hwe.formatted" \
#     --info "${WF_DATA_ROOT}/ukb/orig/UKBv3/imputed_data/info.formatted"

# #######################
# # generation scotland
# #######################

# python ${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py \
#     "${WF_DATA_ROOT}/gen_scotland/public/latest/raw/sumstats/fgwas/13/chr_*.sumstatschr_clean.hdf5" \
#     --outprefix "${WF_RESULTS_ROOT}/qc/gs/neuroticism" \
#     --ldsc-ref "$reffile" \
#     --rsid_readfrombim "${WF_DATA_ROOT}/gen_scotland/public/latest/raw/sumstats/fgwas/SNPs/chr_*_rsids.txt,0,3,1, " \
#     --toest "direct_paternal_maternal_averageparental_population" \
#     --hwe "${WF_DATA_ROOT}/gen_scotland/public/latest/raw/sumstats/fgwas/hwe/chr_*.hwe" \
#     --info "${WF_DATA_ROOT}/gen_scotland/public/latest/raw/sumstats/fgwas/info/combined_clean.info.gz"

# #############
# # QIMR
# ############

# python ${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py \
#     "${WF_DATA_ROOT}/qimr/private/v1/raw/pgs/QIMR_FamilyGWAS/Neuroticism/Neuroticism_Chr*.sumstats.hdf5" \
#     --outprefix "${WF_RESULTS_ROOT}/qc/qimr/neuroticism" \
#     --ldsc-ref "$reffile" \
#     --toest "direct_paternal_maternal_averageparental_population" \
#     --cptid
