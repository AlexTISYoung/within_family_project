#!/usr/bin/bash
source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../../.." && pwd)/config/paths.sh"

"${WF_PROJECT_ROOT}/scripts/qc/runqc_dpw.sh"
"${WF_PROJECT_ROOT}/scripts/qc/runqc_bmi.sh"
"${WF_PROJECT_ROOT}/scripts/qc/runqc_depsymp.sh"
"${WF_PROJECT_ROOT}/scripts/qc/runqc_ea.sh"
"${WF_PROJECT_ROOT}/scripts/qc/runqc_nchildren.sh"
"${WF_PROJECT_ROOT}/scripts/qc/runqc_height.sh"
"${WF_PROJECT_ROOT}/scripts/qc/runqc_income.sh"