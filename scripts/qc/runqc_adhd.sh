#!/usr/bin/bash
source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd)/config/paths.sh"
### Run the easyqc pipeline

reffile="${WF_RESULTS_ROOT}/reference_samples/adhd_ref/adhd_ref.sumstats.gz"


##############
## Geisinger
#############

python "${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py" \
    "${WF_DATA_ROOT}/geisinger/public/latest/raw/sumstats/fgwas/OUTPUT/fGWAS.OUT.GHS145k.hg38.GSA.OMNI.EUR.sampleQC.PCA.WF_GWAS.ADHD.chr*.sumstats.hdf5" \
    --outprefix "${WF_RESULTS_ROOT}/qc/geisinger/adhd" \
    --ldsc-ref "$reffile" \
    --toest "direct_paternal_maternal_averageparental_population" \
    --info "${WF_DATA_ROOT}/geisinger/public/latest/raw/sumstats/fgwas/OUTPUT.SNP_INFO/info.formatted.txt" \
    --hwe "${WF_DATA_ROOT}/geisinger/public/latest/raw/sumstats/fgwas/OUTPUT.SNP_INFO/hwe.formatted.txt" \
    --binary

####
# Finnish twins
####

python "${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py" \
    "${WF_DATA_ROOT}/finn_twin/public/latest/raw/sumstats/fgwas/ADHD.chr*.hdf5" \
    --outprefix "${WF_RESULTS_ROOT}/qc/ft/adhd" \
    --ldsc-ref "$reffile" \
    --effects "direct_averageparental" \
    --toest "direct_population" \
    --hwe "${WF_DATA_ROOT}/finn_twin/public/latest/raw/sumstats/fgwas/snpstats/hardy.hwe" \
    --info /"var/genetics/data/finn_twin/public/latest/raw/sumstats/fgwas/snpstats/info.txt" \
    --binary

################
## iPSYCH
############

python "${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py" \
    "${WF_DATA_ROOT}/ipsych/public/v2/processed/sumstats/sumstats_adhd_export_plinkfiltered.txt" \
    --outprefix "${WF_RESULTS_ROOT}/qc/ipsych/adhd" \
    --effects "direct_averageparental" \
    --toest "direct_population" \
    --ldsc-ref "$reffile"

############
# Finn Gen
############

## 6/19/2023 : This data will hopefully be moved from private to public, and it's likely OK to use it this way, but this is an issue that does need to be resolved in a more permanent way. This code / paradigm shouldn't be copy-pasted or used elsewhere as-is

python "${WF_PROJECT_ROOT}/scripts/package/qc/run_easyqc.py" \
    "${WF_DATA_ROOT}/finngen/private/v1/processed/sumstats/adhd.sumstats.txt" \
    --outprefix "${WF_RESULTS_ROOT}/qc/finngen/adhd" \
    --ldsc-ref "$reffile" \
    --info "${WF_DATA_ROOT}/finngen/private/v1/processed/sumstats/qc.txt" \
    --effects "direct_averageparental" \
    --toest "direct_population"
