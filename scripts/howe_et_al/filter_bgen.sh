#!/usr/bin/bash
source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd)/config/paths.sh"

# -------------------------------------------------------------------------------------------
# description: get plink files needed for howe et al info score analysis
# -------------------------------------------------------------------------------------------

# get dosages from .raw files

keep_dir="${WF_DATA_ROOT}/ukb/private/latest/processed/proj/within_family/howe_info_analysis/keep"

for snp_list in "$keep_dir"/* 
do 
    
    filename=${snp_list##*/}
    file=${filename%.*}

    plink2 --bgen "${WF_DATA_ROOT}/ukb/orig/UKBv3/imputed_data/ukb_imp_chr1_v3.bgen" ref-first \
            --sample "${WF_DATA_ROOT}/ukb/orig/UKBv3/sample/ukb11425_imp_chr1_22_v3_s487395.sample" \
            --keep "${WF_DATA_ROOT}/ukb/private/latest/processed/proj/within_family/howe_info_analysis/all_sibs.txt" \
            --extract ${snp_list} \
            --export A \
            --make-pgen \
            --out "${WF_DATA_ROOT}/ukb/private/latest/processed/proj/within_family/howe_info_analysis/plink_out/${file}"

done


## convert pgen files to .bed to get hard calls

for pfile in "${WF_DATA_ROOT}/ukb/private/v3/processed/proj/within_family/howe_info_analysis/plink_out/snps_0_*.pgen"
do 

    filename=${snp_list##*/}
    prefix=${pfile%.*}
    out=$(basename $prefix)
    
    plink2 --pfile ${prefix} \
            --make-bed \
            --out "${WF_DATA_ROOT}/ukb/private/latest/processed/proj/within_family/howe_info_analysis/plink_out/bed/${out}"

done