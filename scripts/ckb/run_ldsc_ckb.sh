#!/usr/bin/bash
source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd)/config/paths.sh"

ldsc_path="${WF_TOOLS_ROOT}/ldsc/ldsc"
ckb_ld_chr="${WF_DATA_ROOT}/ckb/private/v1/processed/ld_scores/snipar_generated/"

# Select the configured LDSC Python environment
ldsc_python="${WF_LDSC_PYTHON:-python}"

for pheno in "bmi" "height" "bps" "bpd" "agemenarche" "asthma" "cpd" "depsymp" "dpw" "ea" "eversmoker" "fev" "health" "nchildren" "swb"
do

    filein="${WF_RESULTS_ROOT}/qc/ckb/${pheno}/CLEANED.out.gz" # qc'd ckb sumstats for munging
    reffile="${WF_RESULTS_ROOT}/reference_samples/bbj_ref/${pheno}_ref/${pheno}_ref.sumstats.gz" # BBJ reference sumstats
    outprefix="${WF_RESULTS_ROOT}/qc/ckb/${pheno}" # path where ldsc output is saved

    # munge ckb sumstats for population effects 
    "${ldsc_python}" "${ldsc_path}/munge_sumstats.py" \
        --sumstats ${filein} \
        --out ${outprefix}/munged_ecf \
        --signed-sumstats z_population,0 --p PVAL_population --N-col n_population

    # munge ckb sumstats for direct effects 
    "${ldsc_python}" "${ldsc_path}/munge_sumstats.py" \
        --sumstats ${filein} \
        --out ${outprefix}/munged_ecf_direct \
        --signed-sumstats z_direct,0 --p PVAL_direct --N-col n_direct

    # calculate population h2
    "${ldsc_python}" "${ldsc_path}/ldsc.py" \
        --h2 ${outprefix}/munged_ecf.sumstats.gz \
        --ref-ld-chr ${ckb_ld_chr} \
        --w-ld-chr ${ckb_ld_chr} \
        --out ${outprefix}/h2_population

    # calculate direct h2
    "${ldsc_python}" "${ldsc_path}/ldsc.py" \
        --h2 ${outprefix}/munged_ecf_direct.sumstats.gz \
        --ref-ld-chr ${ckb_ld_chr} \
        --w-ld-chr ${ckb_ld_chr} \
        --out ${outprefix}/h2_direct

done

# calculate rg with reference for phenos where we have BBJ ref sumstats
for pheno in "bmi" "height" "bpd" "bps"
do

    reffile="${WF_RESULTS_ROOT}/reference_samples/bbj_ref/${pheno}_ref/${pheno}_ref.sumstats.gz" # BBJ reference sumstats
    outprefix="${WF_RESULTS_ROOT}/qc/ckb/${pheno}" # path where ldsc output is saved

    "${ldsc_python}" "${ldsc_path}/ldsc.py" \
        --rg ${outprefix}/munged_ecf.sumstats.gz,${reffile} \
        --ref-ld-chr ${ckb_ld_chr} \
        --w-ld-chr ${ckb_ld_chr} \
        --out ${outprefix}/refldsc

done