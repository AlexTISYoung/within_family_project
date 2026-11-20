#!/usr/bin/bash
source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd)/config/paths.sh"

## run correlate.py on ckb sumstats

source "${WF_TOOLS_ROOT}/environments/snipar/bin/activate"

processed="${WF_RESULTS_ROOT}/ckb"

for pheno in "asthma_all_chr" "bin_depressive_symptoms_all_chr" "cpd_M_chr" "edu_years_all_chr" "ever_smoker_all_chr" "fev1_mean_all_chr" "ln_drinks_all_chr" "mena_age_F_chr" "num_children_all_chr" "residue_bmi_calc_all_chr" "residue_dbp_mean_all_chr" "residue_sbp_mean_all_chr" "residue_standing_height_mm_all_chr" "satisfaction_level_all_chr" "self_rated_health_all_chr"
do
    PYTHONPATH="${WF_TOOLS_ROOT}/snipar" "${WF_TOOLS_ROOT}/snipar/snipar/scripts/correlate.py" "${WF_DATA_ROOT}/ckb/private/v1/raw/sumstats/Dec_2022/${pheno}@" \
    ${processed}/marginal_corrs/${pheno}_marginal \
    --ldscores "${WF_DATA_ROOT}_dirs/ckb/private/v1/raw/ld_scores/snipar_generated/ldscores/chr_@"
done

mv ${processed}/marginal_corrs/asthma_all_chr_marginal_corrs.txt ${processed}/marginal_corrs/asthma_marginal_corrs.txt
mv ${processed}/marginal_corrs/bin_depressive_symptoms_all_chr_marginal_corrs.txt ${processed}/marginal_corrs/depsymp_marginal_corrs.txt
mv ${processed}/marginal_corrs/cpd_M_chr_marginal_corrs.txt ${processed}/marginal_corrs/cpd_marginal_corrs.txt
mv ${processed}/marginal_corrs/edu_years_all_chr_marginal_corrs.txt ${processed}/marginal_corrs/ea_marginal_corrs.txt
mv ${processed}/marginal_corrs/ever_smoker_all_chr_marginal_corrs.txt ${processed}/marginal_corrs/eversmoker_marginal_corrs.txt
mv ${processed}/marginal_corrs/fev1_mean_all_chr_marginal_corrs.txt ${processed}/marginal_corrs/fev_marginal_corrs.txt
mv ${processed}/marginal_corrs/ln_drinks_all_chr_marginal_corrs.txt ${processed}/marginal_corrs/dpw_marginal_corrs.txt
mv ${processed}/marginal_corrs/mena_age_F_chr_marginal_corrs.txt ${processed}/marginal_corrs/agemenarche_marginal_corrs.txt
mv ${processed}/marginal_corrs/num_children_all_chr_marginal_corrs.txt ${processed}/marginal_corrs/nchildren_marginal_corrs.txt
mv ${processed}/marginal_corrs/residue_bmi_calc_all_chr_marginal_corrs.txt ${processed}/marginal_corrs/bmi_marginal_corrs.txt
mv ${processed}/marginal_corrs/residue_dbp_mean_all_chr_marginal_corrs.txt ${processed}/marginal_corrs/bpd_marginal_corrs.txt
mv ${processed}/marginal_corrs/residue_sbp_mean_all_chr_marginal_corrs.txt ${processed}/marginal_corrs/bps_marginal_corrs.txt
mv ${processed}/marginal_corrs/residue_standing_height_mm_all_chr_marginal_corrs.txt ${processed}/marginal_corrs/height_marginal_corrs.txt
mv ${processed}/marginal_corrs/satisfaction_level_all_chr_marginal_corrs.txt ${processed}/marginal_corrs/swb_marginal_corrs.txt
mv ${processed}/marginal_corrs/self_rated_health_all_chr_marginal_corrs.txt ${processed}/marginal_corrs/health_marginal_corrs.txt
