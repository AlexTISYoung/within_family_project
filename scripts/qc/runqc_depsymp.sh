#!/usr/bin/bash
source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd)/config/paths.sh"
### Run the easyqc pipeline

reffile="${WF_RESULTS_ROOT}/reference_samples/depsymp_ref/depsymp_ref.sumstats.gz"

# ##########
# # MOBA
# #########

# python ${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py \
#     "${WF_DATA_ROOT}/moba/private/v1/raw/sumstats/hdf5/depanx_chr*.sumstats.hdf5" \
#     --outprefix "${WF_RESULTS_ROOT}/qc/moba/depsymp" \
#     --ldsc-ref "$reffile" \
#     --effects "direct_averageparental" \
#     --toest "direct_population"  \
#     --info "${WF_DATA_ROOT}/moba/public/latest/raw/sumstats/fgwas/snpqcstats/sampleQC/info.formatted.txt.gz" \
#     --hwe "${WF_DATA_ROOT}/moba/public/latest/raw/sumstats/fgwas/snpqcstats/sampleQC/hwe.formatted.txt.gz"

# ####################
# # ====== UKB ====== #
# ####################

# python ${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py \
#     "${WF_DATA_ROOT}/ukb/private/v3/processed/proj/within_family/sumstats/depressive.symptoms/depressive.symptoms.sumstats.gz" \
#     --outprefix "${WF_RESULTS_ROOT}/qc/ukb/depsymp" \
#     --effects "direct_averageparental" \
#     --toest "direct_population" \
#     --bim_chromosome 99 \
#     --ldsc-ref "$reffile" \
#     --hwe "${WF_DATA_ROOT}/ukb/hapmap3/hwe/hwe.formatted" \
#     --info "${WF_DATA_ROOT}/ukb/orig/UKBv3/imputed_data/info.formatted"

# #########
# # Hunt
# #########
# # deprcat - depression coded as 8 categories
# # deprcont - depression on continuous scale
# # we use deprcont for now

# python ${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py \
#     "${WF_DATA_ROOT}/hunt/public/latest/raw/sumstats/fgwas/deprCat/deprCat_chr*.sumstats.hdf5" \
#     --outprefix "${WF_RESULTS_ROOT}/qc/hunt/deprcat" \
#     --toest "direct_paternal_maternal_averageparental_population" \
#     --rsid_readfrombim "${WF_DATA_ROOT}/hunt/public/latest/raw/sumstats/fgwas/bimfiles/Eduhunt_results_chr*.bim,0,2,1, " \
#     --ldsc-ref "$reffile" 

# python ${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py \
#     "${WF_DATA_ROOT}/hunt/public/latest/raw/sumstats/fgwas/deprCont/deprCont_chr*.sumstats.hdf5" \
#     --outprefix "${WF_RESULTS_ROOT}/qc/hunt/deprcont" \
#     --toest "direct_paternal_maternal_averageparental_population" \
#     --rsid_readfrombim "${WF_DATA_ROOT}/hunt/public/latest/raw/sumstats/fgwas/bimfiles/Eduhunt_results_chr*.bim,0,2,1, " \
#     --ldsc-ref "$reffile" 

# #############
# # QIMR
# ############

# python ${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py \
#     "${WF_DATA_ROOT}/qimr/private/v1/raw/pgs/QIMR_FamilyGWAS/Depression_Symptoms/DepSym_Chr*.sumstats.hdf5" \
#     --outprefix "${WF_RESULTS_ROOT}/qc/qimr/depsymp" \
#     --ldsc-ref "$reffile" \
#     --toest "direct_paternal_maternal_averageparental_population" \
#     --cptid

# #####################
# # ====== FHS ====== #
# #####################

# python ${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py \
#     "${WF_DATA_ROOT}/fhs/public/v1/processed/sumstats/gwas/dep/chr*.sumstats.hdf5" \
#     --outprefix "${WF_RESULTS_ROOT}/qc/fhs/depsymp" \
#     --toest "direct_paternal_maternal_averageparental_population" \
#     --ldsc-ref $reffile \
#     --cptid

#####################
# ====== CKB ====== #
#####################

python "${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py" \
    "${WF_DATA_ROOT}/ckb/private/v1/processed/sumstats/Dec_2022/bin_depressive_symptoms_all_chr.sumstats.txt" \
    --outprefix "${WF_RESULTS_ROOT}/qc/ckb/depsymp" \
    --effects "direct_averageparental" \
    --toest "direct_population" \
    --af-ref "${WF_RESULTS_ROOT}/qc/otherqc/eas_afs/eas_1kg.frq" \
    --cptid
