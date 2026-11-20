#!/usr/bin/bash
source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd)/config/paths.sh"
### Run the easyqc pipeline

reffile="${WF_RESULTS_ROOT}/reference_samples/ea_ref/ea_ref.sumstats.gz"

# #####################
# # ====== UKB ====== #
# #####################

# python ${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py \
#     "${WF_DATA_ROOT}/ukb/private/v3/processed/proj/within_family/sumstats/EA/EA.sumstats.gz" \
#     --outprefix "${WF_RESULTS_ROOT}/qc/ukb/ea" \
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
#     "${WF_DATA_ROOT}/gen_scotland/public/latest/raw/sumstats/fgwas/14/chr_*.sumstatschr_clean.hdf5" \
#     --outprefix "${WF_RESULTS_ROOT}/qc/gs/ea" \
#     --ldsc-ref "$reffile" \
#     --rsid_readfrombim "${WF_DATA_ROOT}/gen_scotland/public/latest/raw/sumstats/fgwas/SNPs/chr_*_rsids.txt,0,3,1, " \
#     --toest "direct_paternal_maternal_averageparental_population" \
#     --hwe "${WF_DATA_ROOT}/gen_scotland/public/latest/raw/sumstats/fgwas/hwe/chr_*.hwe" \
#     --info "${WF_DATA_ROOT}/gen_scotland/public/latest/raw/sumstats/fgwas/info/combined_clean.info.gz"

# # 0.7833 (0.1071)

# #############
# # Lifelines
# ##########

# python ${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py \
#     "${WF_DATA_ROOT}/lifelines/public/latest/raw/sumstats/fgwas/fgwas_ll_edu.sumstats.gz" \
#     --outprefix "${WF_RESULTS_ROOT}/qc/lifelines/ea" \
#     --ldsc-ref "$reffile" \
#     --effects "direct_averageparental" \
#     --toest "direct_population" \
#     --info "${WF_DATA_ROOT}/lifelines/public/v1/raw/sumstats/fgwas/fgwas_ll_info_hwe.formatted.txt" \
#     --hwe "${WF_DATA_ROOT}/lifelines/public/v1/raw/sumstats/fgwas/fgwas_ll_info_hwe.formatted.txt"
# # 0.8028 (0.1378)


# ##########
# # MOBA
# ############

# python ${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py \
#     "${WF_DATA_ROOT}/moba/private/v1/raw/sumstats/hdf5/edu_chr*.hdf5" \
#     --outprefix "${WF_RESULTS_ROOT}/qc/moba/ea" \
#     --ldsc-ref "$reffile" \
#     --effects "direct_averageparental" \
#     --toest "direct_population"  \
#     --info "${WF_DATA_ROOT}/moba/public/latest/raw/sumstats/fgwas/snpqcstats/sampleQC/info.formatted.txt.gz" \
#     --hwe "${WF_DATA_ROOT}/moba/public/latest/raw/sumstats/fgwas/snpqcstats/sampleQC/hwe.formatted.txt.gz"

# #########
# # Estonian Biobank
# #########


# # estonian bio bnak with controls
# python ${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py \
#     "${WF_DATA_ROOT}/estonian_biobank/public/latest/raw/sumstats/fgwas/newresults/EduYears/controls/EduYears_ext/EduYears_chr*_results.sumstats.hdf5" \
#     --outprefix "${WF_RESULTS_ROOT}/qc/estonian_biobank/ea/" \
#     --ldsc-ref "$reffile" \
#     --toest "direct_paternal_maternal_averageparental_population"  \
#     --hwe "${WF_DATA_ROOT}/estonian_biobank/public/latest/raw/sumstats/fgwas/HWE/chr*.hwe" \
#     --info "${WF_DATA_ROOT}/estonian_biobank/public/latest/raw/sumstats/fgwas/ImputationQuality_formatted.TXT"
# # 0.9661 (0.053)

##########
# STR
##########

python "${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py" \
    "${WF_DATA_ROOT}/str/public/latest/raw/sumstats/fgwas/eduYears/eduYears_chr*.hdf5" \
    --outprefix "${WF_RESULTS_ROOT}/qc/str/ea" \
    --ldsc-ref "$reffile" \
    --effects "direct_averageparental" \
    --toest "direct_population" \
    --bim_bp 3 --bim_a1 4 --bim_a2 5 \
    --info "${WF_DATA_ROOT}/str/public/latest/raw/sumstats/fgwas/SNPstats/info.txt.gz" \
    --hwe "${WF_DATA_ROOT}/str/public/latest/raw/sumstats/fgwas/SNPstats/hardy.txt.gz"

#####
# Finnish twins
#####

python "${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py" \
    "${WF_DATA_ROOT}/finn_twin/public/latest/raw/sumstats/fgwas/EA.chr*.hdf5" \
    --outprefix "${WF_RESULTS_ROOT}/qc/ft/ea" \
    --ldsc-ref "$reffile" \
    --effects "direct_averageparental" \
    --toest "direct_population" \
    --hwe "${WF_DATA_ROOT}/finn_twin/public/latest/raw/sumstats/fgwas/snpstats/hardy.hwe" \
    --info "${WF_DATA_ROOT}/finn_twin/public/latest/raw/sumstats/fgwas/snpstats/info.txt"


# #########
# # Hunt
# ######


# python ${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py \
#     "${WF_DATA_ROOT}/hunt/public/latest/raw/sumstats/fgwas/edu/edu_chr*.sumstats.hdf5" \
#     --outprefix "${WF_RESULTS_ROOT}/qc/hunt/ea" \
#     --ldsc-ref "$reffile" \
#     --toest "direct_paternal_maternal_averageparental_population" \
#     --rsid_readfrombim "${WF_DATA_ROOT}/hunt/public/latest/raw/sumstats/fgwas/bimfiles/Eduhunt_results_chr*.bim,0,2,1, " \
#     --info "${WF_DATA_ROOT}/hunt/public/latest/raw/sumstats/fgwas/snpstats/info.formatted.gz" \
#     --hwe "${WF_DATA_ROOT}/hunt/public/latest/raw/sumstats/fgwas/snpstats/hwe.formatted.gz"

################
# Minnesota twins
################

python "${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py" \
    "${WF_DATA_ROOT}/minn_twins/public/latest/raw/sumstats/fgwas/sumstats/ED_chr*.sumstats.hdf5" \
    --outprefix "${WF_RESULTS_ROOT}/qc/minn_twins/ea" \
    --ldsc-ref "$reffile" \
    --effects "direct_averageparental" \
    --cptid \
    --toest "direct_population"  \
    --hwe "${WF_DATA_ROOT}/minn_twins/public/v1/raw/sumstats/fgwas/sumstats/snpstats/hardy.hwe"

# ################
# # Geisinger
# ############

# python ${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py \
#     "${WF_DATA_ROOT}/geisinger/public/latest/raw/sumstats/fgwas/OUTPUT/fGWAS.OUT.GHS145k.hg38.GSA.OMNI.EUR.sampleQC.PCA.WF_GWAS.Edu_Years.chr*.sumstats.hdf5" \
#     --outprefix "${WF_RESULTS_ROOT}/qc/geisinger/ea" \
#     --ldsc-ref "$reffile" \
#     --toest "direct_paternal_maternal_averageparental_population" \
#     --info "${WF_DATA_ROOT}/geisinger/public/latest/raw/sumstats/fgwas/OUTPUT.SNP_INFO/info.formatted.txt" \
#     --hwe "${WF_DATA_ROOT}/geisinger/public/latest/raw/sumstats/fgwas/OUTPUT.SNP_INFO/hwe.formatted.txt"
# # # 1.0865 (0.332)

# #############
# # Dutch Twins
# #############

# python ${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py \
#     "${WF_DATA_ROOT}/dutch_twin/public/latest/raw/sumstats/fgwas/Education/NTR_Education_CHR*.sumstats.hdf5" \
#     --outprefix "${WF_RESULTS_ROOT}/qc/dutch_twin/ea" \
#     --ldsc-ref "$reffile" \
#     --toest "direct_paternal_maternal_averageparental_population" \
#     --cptid \
#     --info "${WF_DATA_ROOT}/dutch_twin/public/latest/raw/sumstats/fgwas/Info/info.txt.gz" \
#     --hwe "${WF_DATA_ROOT}/dutch_twin/public/latest/raw/sumstats/fgwas/Info/hwe.txt.gz"

# #############
# # QIMR
# ############

# python ${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py \
#     "${WF_DATA_ROOT}/qimr/private/v1/raw/pgs/QIMR_FamilyGWAS/Education/Edu_Chr*.sumstats.hdf5" \
#     --outprefix "${WF_RESULTS_ROOT}/qc/qimr/ea" \
#     --ldsc-ref "$reffile" \
#     --toest "direct_paternal_maternal_averageparental_population" \
#     --cptid

# ############
# # botnia
# ###########

# # do not include in meta for now

# python ${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py \
#     "${WF_DATA_ROOT}/botnia_fam/private/latest/processed/sumstats/fgwas/1/chr_*.sumstats.hdf5" \
#     --outprefix "${WF_RESULTS_ROOT}/qc/botnia/ea" \
#     --ldsc-ref "$reffile" \
#     --effects "direct_averageparental" \
#     --toest "direct_population" \
#     --cptid

################
# iPSYCH
############

# ea
python "${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py" \
    "${WF_DATA_ROOT}/ipsych/public/v2/processed/sumstats/sumstats_ea_export_plinkfiltered.txt" \
    --outprefix "${WF_RESULTS_ROOT}/qc/ipsych/ea" \
    --cptid \
    --effects "direct_averageparental" \
    --toest "direct_population" \
    --ldsc-ref "$reffile"

# gpahs
python "${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py" \
    "${WF_DATA_ROOT}/ipsych/public/latest/processed/sumstats/sumstats_gpa_hs_export_plinkfiltered.txt" \
    --outprefix "${WF_RESULTS_ROOT}/qc/ipsych/gpahs" \
    --effects "direct_averageparental" \
    --toest "direct_population" \
    --cptid \
    --ldsc-ref "$reffile" 

# gpa9
# python ${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py \
#     "${WF_DATA_ROOT}/ipsych/public/latest/processed/sumstats/sumstats_gpa9_export_plinkfiltered.txt" \
#     --outprefix "${WF_RESULTS_ROOT}/qc/ipsych/gpa9" \
#     --effects "direct_averageparental" \
#     --toest "direct_population" \
#     --cptid \
#     --ldsc-ref "$reffile" 

#####################
# ====== CKB ====== #
#####################

python "${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py" \
    "${WF_DATA_ROOT}/ckb/private/v1/processed/sumstats/Dec_2022/edu_years_all_chr.sumstats.txt" \
    --outprefix "${WF_RESULTS_ROOT}/qc/ckb/ea" \
    --effects "direct_averageparental" \
    --toest "direct_population" \
    --af-ref "${WF_RESULTS_ROOT}/qc/otherqc/eas_afs/eas_1kg.frq" \
    --cptid
