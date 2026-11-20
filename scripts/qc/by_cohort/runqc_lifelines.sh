#!/usr/bin/bash
source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../../.." && pwd)/config/paths.sh"

# run qc for all lifelines phenos
# note: make sure to comment out all the other cohorts' code from each file first!!

"${WF_PROJECT_ROOT}/scripts/qc/runqc_bmi.sh"
"${WF_PROJECT_ROOT}/scripts/qc/runqc_chol.sh"
"${WF_PROJECT_ROOT}/scripts/qc/runqc_cognition.sh"
"${WF_PROJECT_ROOT}/scripts/qc/runqc_ea.sh"
"${WF_PROJECT_ROOT}/scripts/qc/runqc_es.sh"
"${WF_PROJECT_ROOT}/scripts/qc/runqc_height.sh"
"${WF_PROJECT_ROOT}/scripts/qc/runqc_hdl.sh"
"${WF_PROJECT_ROOT}/scripts/qc/runqc_ldl.sh"
"${WF_PROJECT_ROOT}/scripts/qc/runqc_tgl.sh"


