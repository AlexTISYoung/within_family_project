#!/usr/bin/bash
source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../../.." && pwd)/config/paths.sh"

ldscpath="${WF_DATA_ROOT}/within_family/ssgac/ldsc_mod"
eur_w_ld_chr="${WF_REFERENCE_ROOT}/ld_ref_panel/eur_w_ld_chr/"
within_family_path="${WF_PROJECT_ROOT}"

ldsc_python="${WF_LDSC_PYTHON:-python}"

## arguments
pheno=$1
cohorts=$2

## loop over cohorts
for cohort in ${cohorts}
do

    echo "Starting ${cohort}"

    echo "Munging!!"
    "${ldsc_python}" "${ldscpath}/munge_sumstats.py" \
    --sumstats ${within_family_path}/processed/qc/${cohort}/${pheno}/CLEANED.out.gz \
    --out ${within_family_path}/processed/qc/${cohort}/${pheno}/populationmunged \
    --N-col n_population --p PVAL_population --signed-sumstats z_population,0

    "${ldsc_python}" "${ldscpath}/munge_sumstats.py" \
    --sumstats ${within_family_path}/processed/qc/${cohort}/${pheno}/CLEANED.out.gz \
    --out ${within_family_path}/processed/qc/${cohort}/${pheno}/directmunged \
    --N-col n_direct --p PVAL_direct --signed-sumstats z_direct,0

    echo "Calculating direct h2"
    "${ldsc_python}" "${ldscpath}/ldsc.py" \
    --h2 ${within_family_path}/processed/qc/${cohort}/${pheno}/directmunged.sumstats.gz \
    --ref-ld-chr ${eur_w_ld_chr} \
    --w-ld-chr ${eur_w_ld_chr} \
    --out ${within_family_path}/processed/qc/${cohort}/${pheno}/direct_h2

    echo "Calculating population h2"
    "${ldsc_python}" "${ldscpath}/ldsc.py" \
    --h2 ${within_family_path}/processed/qc/${cohort}/${pheno}/populationmunged.sumstats.gz \
    --ref-ld-chr ${eur_w_ld_chr} \
    --w-ld-chr ${eur_w_ld_chr} \
    --out ${within_family_path}/processed/qc/${cohort}/${pheno}/population_h2

done