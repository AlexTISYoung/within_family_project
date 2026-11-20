#!/usr/bin/bash
source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd)/config/paths.sh"
### Run the easyqc pipeline

reffile="${WF_RESULTS_ROOT}/reference_samples/hayfever_ref/hayfever_ref.sumstats.gz"

##############
# Estonian Biobank
##############

python "${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py" \
    "${WF_DATA_ROOT}/estonian_biobank/public/latest/raw/sumstats/fgwas/newresults/Hayfever-ext/hayfever_chr*_results.sumstats.hdf5" \
    --outprefix "${WF_RESULTS_ROOT}/qc/estonian_biobank/hayfever" \
    --ldsc-ref $reffile \
    --toest "direct_paternal_maternal_averageparental_population" \
    --hwe "${WF_DATA_ROOT}/estonian_biobank/public/latest/raw/sumstats/fgwas/HWE/chr*.hwe" \
    --info "${WF_DATA_ROOT}/estonian_biobank/public/latest/raw/sumstats/fgwas/ImputationQuality_formatted.TXT" \
    --binary

###############
# Geisinger
##############

python "${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py" \
    "${WF_DATA_ROOT}/geisinger/public/latest/raw/sumstats/fgwas/OUTPUT/fGWAS.OUT.GHS145k.hg38.GSA.OMNI.EUR.sampleQC.PCA.WF_GWAS.HAYFEVER.chr*.sumstats.hdf5" \
    --outprefix "${WF_RESULTS_ROOT}/qc/geisinger/hayfever" \
    --ldsc-ref $reffile \
    --toest "direct_paternal_maternal_averageparental_population" \
    --info "${WF_DATA_ROOT}/geisinger/public/latest/raw/sumstats/fgwas/OUTPUT.SNP_INFO/info.formatted.txt" \
    --hwe "${WF_DATA_ROOT}/geisinger/public/latest/raw/sumstats/fgwas/OUTPUT.SNP_INFO/hwe.formatted.txt" \
    --binary

###############
## iPSYCH
###########

python "${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py" \
    "${WF_DATA_ROOT}/ipsych/public/latest/processed/sumstats/sumstats_hayfever_export_plinkfiltered.txt" \
    --outprefix "${WF_RESULTS_ROOT}/qc/ipsych/hayfever" \
    --effects "direct_averageparental" \
    --toest "direct_population" \
    --cptid \
    --ldsc-ref $reffile \
    --binary

#########
# Hunt
######

python "${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py" \
    "${WF_DATA_ROOT}/hunt/public/latest/raw/sumstats/fgwas/rhinitisEv/rhinitisEv_chr*.sumstats.hdf5" \
    --outprefix "${WF_RESULTS_ROOT}/qc/hunt/hayfever" \
    --ldsc-ref "$reffile" \
    --toest "direct_paternal_maternal_averageparental_population" \
    --rsid_readfrombim "${WF_DATA_ROOT}/hunt/public/latest/raw/sumstats/fgwas/bimfiles/Eduhunt_results_chr*.bim,0,2,1, " \
    --info "${WF_DATA_ROOT}/hunt/public/latest/raw/sumstats/fgwas/snpstats/info.formatted.gz" \
    --hwe "${WF_DATA_ROOT}/hunt/public/latest/raw/sumstats/fgwas/snpstats/hwe.formatted.gz"

#####################
# ====== UKB ====== #
#####################

python "${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py" \
    "${WF_DATA_ROOT}/ukb/private/v3/processed/proj/within_family/sumstats/hayfever/hayfever.sumstats.gz" \
    --outprefix "${WF_RESULTS_ROOT}/qc/ukb/hayfever" \
    --effects "direct_averageparental" \
    --toest "direct_population" \
    --bim_chromosome 99 \
    --ldsc-ref $reffile \
    --hwe "${WF_DATA_ROOT}/ukb/hapmap3/hwe/hwe.formatted" \
    --info "${WF_DATA_ROOT}/ukb/orig/UKBv3/imputed_data/info.formatted"

############
# Finn Gen
############

## 6/19/2023 : This data will hopefully be moved from private to public, and it's likely OK to use it this way, but this is an issue that does need to be resolved in a more permanent way. This code / paradigm shouldn't be copy-pasted or used elsewhere as-is

python "${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py" \
    "${WF_DATA_ROOT}/finngen/private/v1/processed/sumstats/allergic_rhinitis.sumstats.txt" \
    --outprefix "${WF_RESULTS_ROOT}/qc/finngen/hayfever" \
    --ldsc-ref "$reffile" \
    --info "${WF_DATA_ROOT}/finngen/private/v1/processed/sumstats/qc.txt" \
    --effects "direct_averageparental" \
    --toest "direct_population" \
    --binary
