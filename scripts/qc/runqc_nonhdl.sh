#!/usr/bin/bash
source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd)/config/paths.sh"
reffile="${WF_RESULTS_ROOT}/reference_samples/nonhdl_ref/nonhdl_ref.sumstats.gz"

# #########
# # Hunt
# ######

# python ${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py \
#     "${WF_DATA_ROOT}/hunt/public/latest/raw/sumstats/fgwas/hdl_non/hdl_non_chr*.sumstats.hdf5" \
#     --outprefix "${WF_RESULTS_ROOT}/qc/hunt/hdl_non" \
#     --ldsc-ref "$reffile" \
#     --toest "direct_paternal_maternal_averageparental_population" \
#     --rsid_readfrombim "${WF_DATA_ROOT}/hunt/public/latest/raw/sumstats/fgwas/bimfiles/Eduhunt_results_chr*.bim,0,2,1, " \
#     --info "${WF_DATA_ROOT}/hunt/public/latest/raw/sumstats/fgwas/snpstats/info.formatted.gz" \
#     --hwe "${WF_DATA_ROOT}/hunt/public/latest/raw/sumstats/fgwas/snpstats/hwe.formatted.gz"

# ###############
# # Geisinger
# ##############

# python ${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py \
#     "${WF_DATA_ROOT}/geisinger/public/latest/raw/sumstats/fgwas/OUTPUT/fGWAS.OUT.GHS145k.hg38.GSA.OMNI.EUR.sampleQC.PCA.WF_GWAS.nonHDL.all.chr*.sumstats.hdf5" \
#     --outprefix "${WF_RESULTS_ROOT}/qc/geisinger/hdl_non" \
#     --ldsc-ref "$reffile" \
#     --toest "direct_paternal_maternal_averageparental_population"
#     --info "${WF_DATA_ROOT}/geisinger/public/latest/raw/sumstats/fgwas/OUTPUT.SNP_INFO/info.formatted.txt" \
#     --hwe "${WF_DATA_ROOT}/geisinger/public/latest/raw/sumstats/fgwas/OUTPUT.SNP_INFO/hwe.formatted.txt"

# #############
# # Dutch Twins
# #############

# python ${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py \
#     "${WF_DATA_ROOT}/dutch_twin/public/latest/raw/sumstats/fgwas/NoHDL/NTR_NoHDL_CHR*.sumstats.hdf5" \
#     --outprefix "${WF_RESULTS_ROOT}/qc/dutch_twin/nonhdl" \
#     --ldsc-ref "$reffile" \
#     --toest "direct_paternal_maternal_averageparental_population" \
#     --cptid \
#     --info "${WF_DATA_ROOT}/dutch_twin/public/latest/raw/sumstats/fgwas/Info/info.txt.gz" \
#     --hwe "${WF_DATA_ROOT}/dutch_twin/public/latest/raw/sumstats/fgwas/Info/hwe.txt.gz"

# #######################
# # generation scotland
# #######################

# python ${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py \
#     "${WF_DATA_ROOT}/gen_scotland/public/latest/raw/sumstats/fgwas/2/chr_*.sumstatschr_clean.hdf5" \
#     --outprefix "${WF_RESULTS_ROOT}/qc/gs/nonhdl" \
#     --ldsc-ref "$reffile" \
#     --rsid_readfrombim "${WF_DATA_ROOT}/gen_scotland/public/latest/raw/sumstats/fgwas/SNPs/chr_*_rsids.txt,0,3,1, " \
#     --toest "direct_paternal_maternal_averageparental_population" \
#     --hwe "${WF_DATA_ROOT}/gen_scotland/public/latest/raw/sumstats/fgwas/hwe/chr_*.hwe" \
#     --info "${WF_DATA_ROOT}/gen_scotland/public/latest/raw/sumstats/fgwas/info/combined_clean.info.gz"

#############
# botnia
############

python "${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py" \
    "${WF_DATA_ROOT}/botnia_fam/private/latest/processed/sumstats/fgwas/4/chr_*.sumstats.hdf5" \
    --outprefix "${WF_RESULTS_ROOT}/qc/botnia/nonhdl" \
    --ldsc-ref "$reffile" \
    --effects "direct_averageparental" \
    --toest "direct_population" \
    --cptid

# ####################
# # ====== UKB ====== #
# ####################

# python ${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py \
#     "${WF_DATA_ROOT}/ukb/private/v3/processed/proj/within_family/sumstats/nonhdl/nonhdl.sumstats.gz" \
#     --outprefix "${WF_RESULTS_ROOT}/qc/ukb/nonhdl" \
#     --effects "direct_averageparental" \
#     --toest "direct_population" \
#     --bim_chromosome 99 \
#     --ldsc-ref "$reffile" \
#     --hwe "${WF_DATA_ROOT}/ukb/hapmap3/hwe/hwe.formatted" \
#     --info "${WF_DATA_ROOT}/ukb/orig/UKBv3/imputed_data/info.formatted"
