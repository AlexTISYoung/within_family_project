#!/usr/bin/bash
source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd)/config/paths.sh"
### Run the easyqc pipeline

reffile="${WF_RESULTS_ROOT}/reference_samples/height_ref/height_ref.sumstats.gz"

#####################
# ====== UKB ====== #
#####################

python "${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py" \
    "${WF_DATA_ROOT}/ukb/private/v3/processed/proj/within_family/sumstats/height/height.sumstats.gz" \
    --outprefix "${WF_RESULTS_ROOT}/qc/ukb/height" \
    --effects "direct_averageparental" \
    --toest "direct_population" \
    --bim_chromosome 99 \
    --ldsc-ref $reffile \
    --hwe "${WF_DATA_ROOT}/ukb/hapmap3/hwe/hwe.formatted" \
    --info "${WF_DATA_ROOT}/ukb/orig/UKBv3/imputed_data/info.formatted"

######################
# generation scotland
######################

python "${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py" \
    "${WF_DATA_ROOT}/gen_scotland/public/latest/raw/sumstats/fgwas/5/chr_*chr_clean.hdf5" \
    --outprefix "${WF_RESULTS_ROOT}/qc/gs/height" \
    --ldsc-ref $reffile \
    --rsid_readfrombim "${WF_DATA_ROOT}/gen_scotland/public/latest/raw/sumstats/fgwas/SNPs/chr_*_rsids.txt,0,3,1, " \
    --toest "direct_paternal_maternal_averageparental_population" \
    --hwe "${WF_DATA_ROOT}/gen_scotland/public/latest/raw/sumstats/fgwas/hwe/chr_*.hwe" \
    --info "${WF_DATA_ROOT}/gen_scotland/public/latest/raw/sumstats/fgwas/info/combined_clean.info.gz"


#############
# Lifelines
##########

python "${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py" \
    "${WF_DATA_ROOT}/lifelines/public/v1/raw/sumstats/fgwas/fgwas_ll_height18.sumstats.gz" \
    --outprefix "${WF_RESULTS_ROOT}/qc/lifelines/height18" \
    --ldsc-ref $reffile  \
    --effects "direct_averageparental" \
    --toest "direct_population"  \
    --info "${WF_DATA_ROOT}/lifelines/public/v1/raw/sumstats/fgwas/fgwas_ll_info_hwe.formatted.txt" \
    --hwe "${WF_DATA_ROOT}/lifelines/public/v1/raw/sumstats/fgwas/fgwas_ll_info_hwe.formatted.txt"

python "${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py" \
    "${WF_DATA_ROOT}/lifelines/public/v1/raw/sumstats/fgwas/fgwas_ll_height.sumstats.gz" \
    --outprefix "${WF_RESULTS_ROOT}/qc/lifelines/height" \
    --ldsc-ref $reffile  \
    --effects "direct_averageparental" \
    --toest "direct_population"  \
    --info "${WF_DATA_ROOT}/lifelines/public/v1/raw/sumstats/fgwas/fgwas_ll_info_hwe.formatted.txt" \
    --hwe "${WF_DATA_ROOT}/lifelines/public/v1/raw/sumstats/fgwas/fgwas_ll_info_hwe.formatted.txt"


###########
# MOBA
############

python "${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py" \
    "${WF_DATA_ROOT}/moba/private/v1/raw/sumstats/hdf5/ht_chr*.sumstats.hdf5" \
    --outprefix "${WF_RESULTS_ROOT}/qc/moba/height" \
    --ldsc-ref $reffile \
    --effects "direct_averageparental" \
    --toest "direct_population"  \
    --info "${WF_DATA_ROOT}/moba/public/latest/raw/sumstats/fgwas/snpqcstats/sampleQC/info.formatted.txt.gz" \
    --hwe "${WF_DATA_ROOT}/moba/public/latest/raw/sumstats/fgwas/snpqcstats/sampleQC/hwe.formatted.txt.gz"

#########
# Estonian Biobank
#########


# estonian bio bnak with controls
python "${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py" \
    "${WF_DATA_ROOT}/estonian_biobank/public/latest/raw/sumstats/fgwas/newresults/height/height_chr*_results.sumstats.hdf5" \
    --outprefix "${WF_RESULTS_ROOT}/qc/estonian_biobank/height/" \
    --ldsc-ref "$reffile" \
    --toest "direct_paternal_maternal_averageparental_population"  \
    --hwe "${WF_DATA_ROOT}/estonian_biobank/public/latest/raw/sumstats/fgwas/HWE/chr*.hwe" \
    --info "${WF_DATA_ROOT}/estonian_biobank/public/latest/raw/sumstats/fgwas/ImputationQuality_formatted.TXT"

#########
## STR
#########

python "${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py" \
    "${WF_DATA_ROOT}/str/public/latest/raw/sumstats/fgwas/height/height_chr*.hdf5" \
    --outprefix "${WF_RESULTS_ROOT}/qc/str/height" \
    --ldsc-ref $reffile \
    --effects "direct_averageparental" \
    --toest "direct_population" \
    --bim_bp 3 --bim_a1 4 --bim_a2 5 \
    --info "${WF_DATA_ROOT}/str/public/latest/raw/sumstats/fgwas/SNPstats/info.txt.gz" \
    --hwe "${WF_DATA_ROOT}/str/public/latest/raw/sumstats/fgwas/SNPstats/hardy.txt.gz"


####
## Finnish twins
####

python "${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py" \
    "${WF_DATA_ROOT}/finn_twin/public/latest/raw/sumstats/fgwas/height.chr*.hdf5" \
    --outprefix "${WF_RESULTS_ROOT}/qc/ft/height" \
    --ldsc-ref $reffile \
    --effects "direct_averageparental" \
    --toest "direct_population" \
    --hwe "${WF_DATA_ROOT}/finn_twin/public/latest/raw/sumstats/fgwas/snpstats/hardy.hwe" \
    --info "${WF_DATA_ROOT}/finn_twin/public/latest/raw/sumstats/fgwas/snpstats/info.txt"


#########
# Hunt
######


python "${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py" \
    "${WF_DATA_ROOT}/hunt/public/latest/raw/sumstats/fgwas/height/height_chr*.sumstats.hdf5" \
    --outprefix "${WF_RESULTS_ROOT}/qc/hunt/height" \
    --ldsc-ref $reffile \
    --toest "direct_paternal_maternal_averageparental_population" \
    --rsid_readfrombim "${WF_DATA_ROOT}/hunt/public/latest/raw/sumstats/fgwas/bimfiles/Eduhunt_results_chr*.bim,0,2,1, " \
    --info "${WF_DATA_ROOT}/hunt/public/latest/raw/sumstats/fgwas/snpstats/info.formatted.gz" \
    --hwe "${WF_DATA_ROOT}/hunt/public/latest/raw/sumstats/fgwas/snpstats/hwe.formatted.gz"


################
## Minnesota twins
################

python "${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py" \
    "${WF_DATA_ROOT}/minn_twins/public/latest/raw/sumstats/fgwas/sumstats/Height_chr*.sumstats.hdf5" \
    --outprefix "${WF_RESULTS_ROOT}/qc/minn_twins/height" \
    --ldsc-ref $reffile \
    --cptid \
    --effects "direct_averageparental" \
    --toest "direct_population" \
    --hwe "${WF_DATA_ROOT}/minn_twins/public/v1/raw/sumstats/fgwas/sumstats/snpstats/hardy.hwe"


################
# Geisinger
############

python "${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py" \
    "${WF_DATA_ROOT}/geisinger/public/latest/raw/sumstats/fgwas/OUTPUT/fGWAS.OUT.GHS145k.hg38.GSA.OMNI.EUR.sampleQC.PCA.WF_GWAS.HEIGHT.std.chr*.sumstats.hdf5" \
    --outprefix "${WF_RESULTS_ROOT}/qc/geisinger/height" \
    --ldsc-ref $reffile \
    --toest "direct_paternal_maternal_averageparental_population" \
    --info "${WF_DATA_ROOT}/geisinger/public/latest/raw/sumstats/fgwas/OUTPUT.SNP_INFO/info.formatted.txt" \
    --hwe "${WF_DATA_ROOT}/geisinger/public/latest/raw/sumstats/fgwas/OUTPUT.SNP_INFO/hwe.formatted.txt"

#############
# Dutch Twins
#############

python "${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py" \
    "${WF_DATA_ROOT}/dutch_twin/public/latest/raw/sumstats/fgwas/Height/NTR_Height_CHR*.sumstats.hdf5" \
    --outprefix "${WF_RESULTS_ROOT}/qc/dutch_twin/height" \
    --ldsc-ref "$reffile" \
    --toest "direct_paternal_maternal_averageparental_population" \
    --cptid \
    --info "${WF_DATA_ROOT}/dutch_twin/public/latest/raw/sumstats/fgwas/Info/info.txt.gz" \
    --hwe "${WF_DATA_ROOT}/dutch_twin/public/latest/raw/sumstats/fgwas/Info/hwe.txt.gz"

############
# QIMR
###########

python "${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py" \
    "${WF_DATA_ROOT}/qimr/private/v1/raw/pgs/QIMR_FamilyGWAS/Height/Height_Chr*.sumstats.hdf5" \
    --outprefix "${WF_RESULTS_ROOT}/qc/qimr/height" \
    --ldsc-ref "$reffile" \
    --toest "direct_paternal_maternal_averageparental_population" \
    --cptid

############
## botnia
##########

python "${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py" \
    "${WF_DATA_ROOT}/botnia_fam/private/latest/processed/sumstats/fgwas/5/chr_*.sumstats.hdf5" \
    --outprefix "${WF_RESULTS_ROOT}/qc/botnia/height" \
    --ldsc-ref "$reffile" \
    --effects "direct_averageparental" \
    --toest "direct_population" \
    --cptid

#####################
# ====== FHS ====== #
#####################

python "${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py" \
    "${WF_DATA_ROOT}/fhs/public/v1/processed/sumstats/gwas/height/chr*.sumstats.hdf5" \
    --outprefix "${WF_RESULTS_ROOT}/qc/fhs/height" \
    --toest "direct_paternal_maternal_averageparental_population" \
    --ldsc-ref $reffile \
    --cptid

###################
## ====== CKB ====== #
###################

python "${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py" \
    "${WF_DATA_ROOT}/ckb/private/v1/processed/sumstats/Dec_2022/residue_standing_height_mm_all_chr.sumstats.txt" \
    --outprefix "${WF_RESULTS_ROOT}/qc/ckb/height" \
    --effects "direct_averageparental" \
    --toest "direct_population" \
    --af-ref "${WF_RESULTS_ROOT}/qc/otherqc/eas_afs/eas_1kg.frq" \
    --cptid

############
# Finn Gen
############

python "${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py" \
    "${WF_DATA_ROOT}/finngen/private/v1/processed/sumstats/height.sumstats.txt" \
    --outprefix "${WF_RESULTS_ROOT}/qc/finngen/height" \
    --ldsc-ref "$reffile" \
    --info "${WF_DATA_ROOT}/finngen/private/v1/processed/sumstats/qc.txt" \
    --effects "direct_averageparental" \
    --toest "direct_population"
