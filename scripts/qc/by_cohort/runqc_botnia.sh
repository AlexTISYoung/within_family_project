#!/usr/bin/bash
source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../../.." && pwd)/config/paths.sh"

# run qc for all botnia phenos
# note: make sure to comment out all the other cohorts' code from each file first!!

"${WF_PROJECT_ROOT}/scripts/qc/runqc_ea.sh"
"${WF_PROJECT_ROOT}/scripts/qc/runqc_hdl.sh"
"${WF_PROJECT_ROOT}/scripts/qc/runqc_nonhdl.sh"
"${WF_PROJECT_ROOT}/scripts/qc/runqc_height.sh"
"${WF_PROJECT_ROOT}/scripts/qc/runqc_bmi.sh"
"${WF_PROJECT_ROOT}/scripts/qc/runqc_bpd.sh"
"${WF_PROJECT_ROOT}/scripts/qc/runqc_bps.sh"