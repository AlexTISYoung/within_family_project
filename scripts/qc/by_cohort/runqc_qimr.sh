#!/usr/bin/bash
source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../../.." && pwd)/config/paths.sh"

# run qc for all qimr phenos
# note: make sure to comment out all the other cohorts' code from each file first!!

# ${WF_PROJECT_ROOT}/scripts/qc/runqc_aafb.sh
# ${WF_PROJECT_ROOT}/scripts/qc/runqc_bmi.sh
# ${WF_PROJECT_ROOT}/scripts/qc/runqc_cpd.sh
"${WF_PROJECT_ROOT}/scripts/qc/runqc_depression.sh"
# ${WF_PROJECT_ROOT}/scripts/qc/runqc_depsymp.sh
# ${WF_PROJECT_ROOT}/scripts/qc/runqc_dpw.sh
# ${WF_PROJECT_ROOT}/scripts/qc/runqc_ea.sh
# ${WF_PROJECT_ROOT}/scripts/qc/runqc_eversmoker.sh
"${WF_PROJECT_ROOT}/scripts/qc/runqc_hdl.sh"
# ${WF_PROJECT_ROOT}/scripts/qc/runqc_height.sh
# ${WF_PROJECT_ROOT}/scripts/qc/runqc_agemenarche.sh
"${WF_PROJECT_ROOT}/scripts/qc/runqc_cognition.sh"
"${WF_PROJECT_ROOT}/scripts/qc/runqc_neuroticism.sh"
"${WF_PROJECT_ROOT}/scripts/qc/runqc_nchildren.sh"
"${WF_PROJECT_ROOT}/scripts/qc/runqc_swb.sh"

echo "done with all!"