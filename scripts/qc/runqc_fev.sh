#!/usr/bin/bash
source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd)/config/paths.sh"

reffile="${WF_RESULTS_ROOT}/reference_samples/fev_ref/fev_ref.sumstats.gz"

# #########
# # Hunt
# #######


# python ${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py \
#     "${WF_DATA_ROOT}/hunt/public/latest/raw/sumstats/fgwas/fev1/fev1_chr*.sumstats.hdf5" \
#     --outprefix "${WF_RESULTS_ROOT}/qc/hunt/fev1" \
#     --ldsc-ref "$reffile" \
#     --toest "direct_paternal_maternal_averageparental_population" \
#     --rsid_readfrombim "${WF_DATA_ROOT}/hunt/public/latest/raw/sumstats/fgwas/bimfiles/Eduhunt_results_chr*.bim,0,2,1, " \
#     --info "${WF_DATA_ROOT}/hunt/public/latest/raw/sumstats/fgwas/snpstats/info.formatted.gz" \
#     --hwe "${WF_DATA_ROOT}/hunt/public/latest/raw/sumstats/fgwas/snpstats/hwe.formatted.gz"


# ###############
# # Geisinger
# ##############

# python ${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py \
#     "${WF_DATA_ROOT}/geisinger/public/latest/raw/sumstats/fgwas/OUTPUT/fGWAS.OUT.GHS145k.hg38.GSA.OMNI.EUR.sampleQC.PCA.WF_GWAS.FEV1.chr*.sumstats.hdf5" \
#     --outprefix "${WF_RESULTS_ROOT}/qc/geisinger/fev" \
#     --ldsc-ref "$reffile" \
#     --toest "direct_paternal_maternal_averageparental_population" \
#     --info "${WF_DATA_ROOT}/geisinger/public/latest/raw/sumstats/fgwas/OUTPUT.SNP_INFO/info.formatted.txt" \
#     --hwe "${WF_DATA_ROOT}/geisinger/public/latest/raw/sumstats/fgwas/OUTPUT.SNP_INFO/hwe.formatted.txt"

# ####################
# ====== UKB ====== #
# ####################

# python ${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py \
#     "${WF_DATA_ROOT}/ukb/private/v3/processed/proj/within_family/sumstats/FEV1/FEV1.sumstats.gz" \
#     --outprefix "${WF_RESULTS_ROOT}/qc/ukb/fev" \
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
#     "${WF_DATA_ROOT}/gen_scotland/public/latest/raw/sumstats/fgwas/4/chr_*.sumstatschr_clean.hdf5" \
#     --outprefix "${WF_RESULTS_ROOT}/qc/gs/fev" \
#     --ldsc-ref "$reffile" \
#     --rsid_readfrombim "${WF_DATA_ROOT}/gen_scotland/public/latest/raw/sumstats/fgwas/SNPs/chr_*_rsids.txt,0,3,1, " \
#     --toest "direct_paternal_maternal_averageparental_population" \
#     --hwe "${WF_DATA_ROOT}/gen_scotland/public/latest/raw/sumstats/fgwas/hwe/chr_*.hwe" \
#     --info "${WF_DATA_ROOT}/gen_scotland/public/latest/raw/sumstats/fgwas/info/combined_clean.info.gz"

#####################
# ====== CKB ====== #
#####################

python "${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py" \
    "${WF_DATA_ROOT}/ckb/private/v1/processed/sumstats/Dec_2022/fev1_mean_all_chr.sumstats.txt" \
    --outprefix "${WF_RESULTS_ROOT}/qc/ckb/fev" \
    --effects "direct_averageparental" \
    --toest "direct_population" \
    --af-ref "${WF_RESULTS_ROOT}/qc/otherqc/eas_afs/eas_1kg.frq" \
    --cptid