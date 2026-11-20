#!/bin/bash
source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd)/config/paths.sh"

cd "${WF_RESULTS_ROOT}/qc/ckb/allele_freq"

# for chr in {1..22}; do
#       plink2 --bfile ${WF_DATA_ROOT}/1000G/public/20130502/processed/gen/EAS/EAS_chr${chr}_phase3_shapeit2_mvncall_integrated_v5a.20130502 --make-pgen --out ${WF_DATA_ROOT}/1000G/public/20130502/processed/gen/EAS/plink2/EAS_chr${chr}_phase3_shapeit2_mvncall_integrated_v5a.20130502
# done

plink2 --pmerge-list "${WF_DATA_ROOT}/1000G/public/20130502/processed/gen/EAS/plink2/EAS_allchr_files.txt" \
      --set-all-var-ids "@:#" \
      --freq cols=-chrom,+reffreq,-altfreq,-nobs

sed "1s/.*/ChrPosID\ta1\ta2\tfreq1/" "${WF_RESULTS_ROOT}/qc/otherqc/eas_afs/plink2.afreq" > "${WF_RESULTS_ROOT}/qc/otherqc/eas_afs/eas_1kg.frq"