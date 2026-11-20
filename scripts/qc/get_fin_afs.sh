#!/usr/bin/env bash
source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd)/config/paths.sh"

# -----------------------------------------------------------------------------------------------------------------
## get finnish af ref file from 1kG data
# -----------------------------------------------------------------------------------------------------------------

cd "${WF_RESULTS_ROOT}/qc/otherqc/fin_afs"

plink2 --pmerge-list "${WF_DATA_ROOT}/1000G/public/20130502/processed/genotyped/fin/plink2/fin_allchr_files.txt" \
      --set-all-var-ids "@:#" \
      --freq cols=-chrom,+reffreq,-altfreq,-nobs

sed "1s/.*/ChrPosID    a1    a2    freq1/" "${WF_RESULTS_ROOT}/qc/otherqc/fin_afs/plink2.afreq" > "${WF_RESULTS_ROOT}/qc/otherqc/fin_afs/fin_1kg.frq"