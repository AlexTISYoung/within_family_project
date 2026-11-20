#!/usr/bin/bash
source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../../.." && pwd)/config/paths.sh"

## stratified LDSC analysis. based off ${WF_DATA_ROOT}/projects/EA4/code/partitionedLDSC/runldsc.sh and https://github.com/bulik/ldsc/wiki/Partitioned-Heritability-from-Continuous-Annotations

ldscpath="${WF_DATA_ROOT}/code/ssgac/ssgac/ldsc_mod"
merge_alleles="${WF_DATA_ROOT}/misc/hapmap/hapmap3.snplist"
ea4_dir="${WF_DATA_ROOT}/proj/ea4"
within_family_directory="${WF_PROJECT_ROOT}"

for pheno in "height" "ea"
do
  for effect in "direct" "population"
  do
    
    # == Using Phase 3 data == #
    echo "Running Stratified LDSC for ${pheno} ${effect}"
    python ${ldscpath}/ldsc.py \
      --h2 ${within_family_directory}/processed/package_output/${pheno}/${effect}munged.sumstats.gz \
      --ref-ld-chr ${ea4_dir}/derived_data/partitionedLDSC/rawdata/1000G_Phase3_baselineLD_ldscores/baselineLD. \
      --frqfile-chr ${ea4_dir}/derived_data/partitionedLDSC/rawdata/1000G_Phase3_frq/1000G.EUR.QC. \
      --w-ld-chr ${ea4_dir}/derived_data/partitionedLDSC/rawdata/1000G_Phase3_weights_hm3_no_MHC/weights.hm3_noMHC. \
      --overlap-annot \
      --print-coefficients \
      --print-delete-vals \
      --out ${within_family_directory}/processed/ldsc/stratified_ldsc/${pheno}/${effect}.baselineLD


    echo "Using Cahoy et al annotations - baseline controls"
    python ${ldscpath}/ldsc.py \
      --h2 ${within_family_directory}/processed/package_output/${pheno}/${effect}munged.sumstats.gz \
      --ref-ld-chr ${ea4_dir}/derived_data/partitionedLDSC/rawdata/Cahoy_1000Gv3_ldscores/Cahoy.1.,${ea4_dir}/derived_data/partitionedLDSC/rawdata/1000G_Phase3_baselineLD_ldscores/baselineLD. \
      --frqfile-chr ${ea4_dir}/derived_data/partitionedLDSC/rawdata/1000G_Phase3_frq/1000G.EUR.QC. \
      --w-ld-chr ${ea4_dir}/derived_data/partitionedLDSC/rawdata/1000G_Phase3_weights_hm3_no_MHC/weights.hm3_noMHC. \
      --overlap-annot \
      --print-coefficients \
      --print-delete-vals \
      --out ${within_family_directory}/processed/ldsc/stratified_ldsc/${pheno}/${effect}.cahoy.1

    python ${ldscpath}/ldsc.py \
      --h2 ${within_family_directory}/processed/package_output/${pheno}/${effect}munged.sumstats.gz \
      --ref-ld-chr ${ea4_dir}/derived_data/partitionedLDSC/rawdata/Cahoy_1000Gv3_ldscores/Cahoy.2.,${ea4_dir}/derived_data/partitionedLDSC/rawdata/1000G_Phase3_baselineLD_ldscores/baselineLD. \
      --frqfile-chr ${ea4_dir}/derived_data/partitionedLDSC/rawdata/1000G_Phase3_frq/1000G.EUR.QC. \
      --w-ld-chr ${ea4_dir}/derived_data/partitionedLDSC/rawdata/1000G_Phase3_weights_hm3_no_MHC/weights.hm3_noMHC. \
      --overlap-annot \
      --print-coefficients \
      --print-delete-vals \
      --out ${within_family_directory}/processed/ldsc/stratified_ldsc/${pheno}/${effect}.cahoy.2

    python ${ldscpath}/ldsc.py \
      --h2 ${within_family_directory}/processed/package_output/${pheno}/${effect}munged.sumstats.gz \
      --ref-ld-chr ${ea4_dir}/derived_data/partitionedLDSC/rawdata/Cahoy_1000Gv3_ldscores/Cahoy.3.,${ea4_dir}/derived_data/partitionedLDSC/rawdata/1000G_Phase3_baselineLD_ldscores/baselineLD. \
      --frqfile-chr ${ea4_dir}/derived_data/partitionedLDSC/rawdata/1000G_Phase3_frq/1000G.EUR.QC. \
      --w-ld-chr ${ea4_dir}/derived_data/partitionedLDSC/rawdata/1000G_Phase3_weights_hm3_no_MHC/weights.hm3_noMHC. \
      --overlap-annot \
      --print-coefficients \
      --print-delete-vals \
      --out ${within_family_directory}/processed/ldsc/stratified_ldsc/${pheno}/${effect}.cahoy.3

    echo "Using Cahoy et al annotations - baseline controls + cahoy controls"

    python ${ldscpath}/ldsc.py \
      --h2 ${within_family_directory}/processed/package_output/${pheno}/${effect}munged.sumstats.gz \
      --ref-ld-chr ${ea4_dir}/derived_data/partitionedLDSC/rawdata/Cahoy_1000Gv3_ldscores/Cahoy.1.,${ea4_dir}/derived_data/partitionedLDSC/rawdata/Cahoy_1000Gv3_ldscores/Cahoy.control.,${ea4_dir}/derived_data/partitionedLDSC/rawdata/1000G_Phase3_baselineLD_ldscores/baselineLD. \
      --frqfile-chr ${ea4_dir}/derived_data/partitionedLDSC/rawdata/1000G_Phase3_frq/1000G.EUR.QC. \
      --w-ld-chr ${ea4_dir}/derived_data/partitionedLDSC/rawdata/1000G_Phase3_weights_hm3_no_MHC/weights.hm3_noMHC. \
      --overlap-annot \
      --print-coefficients \
      --print-delete-vals \
      --out ${within_family_directory}/processed/ldsc/stratified_ldsc/${pheno}/${effect}.cahoy.1.control


    python ${ldscpath}/ldsc.py \
      --h2 ${within_family_directory}/processed/package_output/${pheno}/${effect}munged.sumstats.gz \
      --ref-ld-chr ${ea4_dir}/derived_data/partitionedLDSC/rawdata/Cahoy_1000Gv3_ldscores/Cahoy.2.,${ea4_dir}/derived_data/partitionedLDSC/rawdata/Cahoy_1000Gv3_ldscores/Cahoy.control.,${ea4_dir}/derived_data/partitionedLDSC/rawdata/1000G_Phase3_baselineLD_ldscores/baselineLD. \
      --frqfile-chr ${ea4_dir}/derived_data/partitionedLDSC/rawdata/1000G_Phase3_frq/1000G.EUR.QC. \
      --w-ld-chr ${ea4_dir}/derived_data/partitionedLDSC/rawdata/1000G_Phase3_weights_hm3_no_MHC/weights.hm3_noMHC. \
      --overlap-annot \
      --print-coefficients \
      --print-delete-vals \
      --out ${within_family_directory}/processed/ldsc/stratified_ldsc/${pheno}/${effect}.cahoy.2.control

    python ${ldscpath}/ldsc.py \
      --h2 ${within_family_directory}/processed/package_output/${pheno}/${effect}munged.sumstats.gz \
      --ref-ld-chr ${ea4_dir}/derived_data/partitionedLDSC/rawdata/Cahoy_1000Gv3_ldscores/Cahoy.3.,${ea4_dir}/derived_data/partitionedLDSC/rawdata/Cahoy_1000Gv3_ldscores/Cahoy.control.,${ea4_dir}/derived_data/partitionedLDSC/rawdata/1000G_Phase3_baselineLD_ldscores/baselineLD. \
      --frqfile-chr ${ea4_dir}/derived_data/partitionedLDSC/rawdata/1000G_Phase3_frq/1000G.EUR.QC. \
      --w-ld-chr ${ea4_dir}/derived_data/partitionedLDSC/rawdata/1000G_Phase3_weights_hm3_no_MHC/weights.hm3_noMHC. \
      --overlap-annot \
      --print-coefficients \
      --print-delete-vals \
      --out ${within_family_directory}/processed/ldsc/stratified_ldsc/${pheno}/${effect}.cahoy.3.control


    echo "=================="
    echo "Done! :)"
    echo "=================="
    
  done
done