#!/usr/bin/bash
source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd)/config/paths.sh"
### Run the easyqc pipeline
# Ever smoker


reffile="${WF_RESULTS_ROOT}/reference_samples/eversmoker_ref/eversmoker_ref.sumstats.gz"

################
## Minnesota twins
################


python "${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py" \
    "${WF_DATA_ROOT}/minn_twins/public/latest/raw/sumstats/fgwas/sumstats/ES_chr*.sumstats.hdf5" \
    --outprefix "${WF_RESULTS_ROOT}/qc/minn_twins/es" \
    --ldsc-ref "$reffile" \
    --cptid \
    --effects "direct_averageparental" \
    --toest "direct_population" \
    --hwe "${WF_DATA_ROOT}/minn_twins/public/v1/raw/sumstats/fgwas/sumstats/snpstats/hardy.hwe" \
    --binary

##############
# Estonian Biobank
##############

python "${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py" \
    "${WF_DATA_ROOT}/estonian_biobank/public/latest/raw/sumstats/fgwas/newresults/SMOKING_ext/SMOKE_chr*_results.sumstats.hdf5" \
    --outprefix "${WF_RESULTS_ROOT}/qc/estonian_biobank/smoking" \
    --ldsc-ref "$reffile" \
    --toest "direct_paternal_maternal_averageparental_population" \
    --hwe "${WF_DATA_ROOT}/estonian_biobank/public/latest/raw/sumstats/fgwas/HWE/chr*.hwe" \
    --info "${WF_DATA_ROOT}/estonian_biobank/public/latest/raw/sumstats/fgwas/ImputationQuality_formatted.TXT" \
    --binary


#############
# Geisinger
#############

python "${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py" \
    "${WF_DATA_ROOT}/geisinger/public/latest/raw/sumstats/fgwas/OUTPUT/fGWAS.OUT.GHS145k.hg38.GSA.OMNI.EUR.sampleQC.PCA.WF_GWAS.SMOKE_EVER.chr*.sumstats.hdf5" \
    --outprefix "${WF_RESULTS_ROOT}/qc/geisinger/es" \
    --ldsc-ref "$reffile" \
    --toest "direct_paternal_maternal_averageparental_population" \
    --info "${WF_DATA_ROOT}/geisinger/public/latest/raw/sumstats/fgwas/OUTPUT.SNP_INFO/info.formatted.txt" \
    --hwe "${WF_DATA_ROOT}/geisinger/public/latest/raw/sumstats/fgwas/OUTPUT.SNP_INFO/hwe.formatted.txt" \
    --binary

##############
# Lifelines
##############

python "${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py" \
    "${WF_DATA_ROOT}/lifelines/public/latest/raw/sumstats/fgwas/fgwas_ll_smk18.sumstats.gz" \
    --outprefix "${WF_RESULTS_ROOT}/qc/lifelines/es18" \
    --ldsc-ref "$reffile" \
    --effects "direct_averageparental" \
    --toest "direct_population" \
    --info "${WF_DATA_ROOT}/lifelines/public/v1/raw/sumstats/fgwas/fgwas_ll_info_hwe.formatted.txt" \
    --hwe "${WF_DATA_ROOT}/lifelines/public/v1/raw/sumstats/fgwas/fgwas_ll_info_hwe.formatted.txt" \
    --binary


python "${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py" \
    "${WF_DATA_ROOT}/lifelines/public/latest/raw/sumstats/fgwas/fgwas_ll_smk.sumstats.gz" \
    --outprefix "${WF_RESULTS_ROOT}/qc/lifelines/es" \
    --ldsc-ref "$reffile" \
    --effects "direct_averageparental" \
    --toest "direct_population" \
    --info "${WF_DATA_ROOT}/lifelines/public/v1/raw/sumstats/fgwas/fgwas_ll_info_hwe.formatted.txt" \
    --hwe "${WF_DATA_ROOT}/lifelines/public/v1/raw/sumstats/fgwas/fgwas_ll_info_hwe.formatted.txt" \
    --binary

#########
# Hunt
######

python "${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py" \
    "${WF_DATA_ROOT}/hunt/public/latest/raw/sumstats/fgwas/smoEv/smoEv_chr*.sumstats.hdf5" \
    --outprefix "${WF_RESULTS_ROOT}/qc/hunt/es" \
    --ldsc-ref "$reffile" \
    --toest "direct_paternal_maternal_averageparental_population" \
    --rsid_readfrombim "${WF_DATA_ROOT}/hunt/public/latest/raw/sumstats/fgwas/bimfiles/Eduhunt_results_chr*.bim,0,2,1, " \
    --info "${WF_DATA_ROOT}/hunt/public/latest/raw/sumstats/fgwas/snpstats/info.formatted.gz" \
    --hwe "${WF_DATA_ROOT}/hunt/public/latest/raw/sumstats/fgwas/snpstats/hwe.formatted.gz" \
    --binary

#####
# Finnish twins
#####

python "${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py" \
    "${WF_DATA_ROOT}/finn_twin/public/latest/raw/sumstats/fgwas/eversmk.chr*.hdf5" \
    --outprefix "${WF_RESULTS_ROOT}/qc/ft/es" \
    --ldsc-ref "$reffile" \
    --effects "direct_averageparental" \
    --toest "direct_population" \
    --hwe "${WF_DATA_ROOT}/finn_twin/public/latest/raw/sumstats/fgwas/snpstats/hardy.hwe" \
    --info "${WF_DATA_ROOT}/finn_twin/public/latest/raw/sumstats/fgwas/snpstats/info.txt" \
    --binary

#############
# Dutch Twins
#############

python "${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py" \
    "${WF_DATA_ROOT}/dutch_twin/public/latest/raw/sumstats/fgwas/EverSmoke/NTR_EverSmoke_CHR*.sumstats.hdf5" \
    --outprefix "${WF_RESULTS_ROOT}/qc/dutch_twin/es" \
    --ldsc-ref "$reffile" \
    --toest "direct_paternal_maternal_averageparental_population" \
    --cptid \
    --info "${WF_DATA_ROOT}/dutch_twin/public/latest/raw/sumstats/fgwas/Info/info.txt.gz" \
    --hwe "${WF_DATA_ROOT}/dutch_twin/public/latest/raw/sumstats/fgwas/Info/hwe.txt.gz" \
    --binary


####################
## ====== UKB ====== #
####################

python "${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py" \
    "${WF_DATA_ROOT}/ukb/private/v3/processed/proj/within_family/sumstats/ever.smoked/ever.smoked.sumstats.gz" \
    --outprefix "${WF_RESULTS_ROOT}/qc/ukb/es" \
    --effects "direct_averageparental" \
    --toest "direct_population" \
    --bim_chromosome 99 \
    --ldsc-ref "$reffile" \
    --hwe "${WF_DATA_ROOT}/ukb/hapmap3/hwe/hwe.formatted" \
    --info "${WF_DATA_ROOT}/ukb/orig/UKBv3/imputed_data/info.formatted" \
    --binary

#############
# QIMR
############

python "${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py" \
    "${WF_DATA_ROOT}/qimr/private/v1/raw/pgs/QIMR_FamilyGWAS/EverSmoker/EverSmoker_Chr*.sumstats.hdf5" \
    --outprefix "${WF_RESULTS_ROOT}/qc/qimr/eversmoker" \
    --ldsc-ref "$reffile" \
    --toest "direct_paternal_maternal_averageparental_population" \
    --cptid \
    --binary

####################
## ====== CKB ====== #
####################

python "${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py" \
    "${WF_DATA_ROOT}/ckb/private/v1/processed/sumstats/Dec_2022/ever_smoker_all_chr.sumstats.txt" \
    --outprefix "${WF_RESULTS_ROOT}/qc/ckb/eversmoker" \
    --effects "direct_averageparental" \
    --toest "direct_population" \
    --af-ref "${WF_RESULTS_ROOT}/qc/otherqc/eas_afs/eas_1kg.frq" \
    --cptid \
    --binary

############
## Finn Gen
############

## 6/19/2023 : This data will hopefully be moved from private to public, and it's likely OK to use it this way, but this is an issue that does need to be resolved in a more permanent way. This code / paradigm shouldn't be copy-pasted or used elsewhere as-is

python "${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py" \
    "${WF_DATA_ROOT}/finngen/private/v1/processed/sumstats/ever_smoker.sumstats.txt" \
    --outprefix "${WF_RESULTS_ROOT}/qc/finngen/eversmoker" \
    --ldsc-ref "$reffile" \
    --info "${WF_DATA_ROOT}/finngen/private/v1/processed/sumstats/qc.txt" \
    --effects "direct_averageparental" \
    --toest "direct_population" \
    --binary
