#!/usr/bin/bash
source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../../.." && pwd)/config/paths.sh"

# run qc for all ukb phenos
# note: make sure to comment out all the other cohorts' code from each file first!!

# ${WF_PROJECT_ROOT}/scripts/qc/runqc_height.sh &
# ${WF_PROJECT_ROOT}/scripts/qc/runqc_neuroticism.sh &
# ${WF_PROJECT_ROOT}/scripts/qc/runqc_fev.sh &
# ${WF_PROJECT_ROOT}/scripts/qc/runqc_swb.sh &
# ${WF_PROJECT_ROOT}/scripts/qc/runqc_agemenarche.sh &
# wait

# ${WF_PROJECT_ROOT}/scripts/qc/runqc_eversmoker.sh &
# ${WF_PROJECT_ROOT}/scripts/qc/runqc_ea.sh &
# ${WF_PROJECT_ROOT}/scripts/qc/runqc_cognition.sh &
# ${WF_PROJECT_ROOT}/scripts/qc/runqc_bmi.sh &
# ${WF_PROJECT_ROOT}/scripts/qc/runqc_aafb.sh &
# wait

# ${WF_PROJECT_ROOT}/scripts/qc/runqc_cpd.sh &
# ${WF_PROJECT_ROOT}/scripts/qc/runqc_dpw.sh &
# ${WF_PROJECT_ROOT}/scripts/qc/runqc_cannabis.sh &
# ${WF_PROJECT_ROOT}/scripts/qc/runqc_hhincome.sh &
# ${WF_PROJECT_ROOT}/scripts/qc/runqc_health.sh &
# ${WF_PROJECT_ROOT}/scripts/qc/runqc_depsymp.sh &
# wait

"${WF_PROJECT_ROOT}/scripts/qc/runqc_asthma.sh"
"${WF_PROJECT_ROOT}/scripts/qc/runqc_bps.sh"
"${WF_PROJECT_ROOT}/scripts/qc/runqc_bpd.sh"
"${WF_PROJECT_ROOT}/scripts/qc/runqc_eczema.sh"
"${WF_PROJECT_ROOT}/scripts/qc/runqc_hdl.sh"
"${WF_PROJECT_ROOT}/scripts/qc/runqc_nonhdl.sh"
"${WF_PROJECT_ROOT}/scripts/qc/runqc_income.sh"
"${WF_PROJECT_ROOT}/scripts/qc/runqc_migraine.sh"
"${WF_PROJECT_ROOT}/scripts/qc/runqc_morningperson.sh"
"${WF_PROJECT_ROOT}/scripts/qc/runqc_nchildren.sh"
"${WF_PROJECT_ROOT}/scripts/qc/runqc_nearsight.sh"
