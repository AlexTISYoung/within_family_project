#!/usr/bin/env bash
# Source this file before running shell workflows.  Existing WF_* settings win.
_wf_config_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
export WF_PROJECT_ROOT="${WF_PROJECT_ROOT:-$(cd -- "${_wf_config_dir}/.." && pwd)}"
export WF_DATA_ROOT="${WF_DATA_ROOT:-${WF_PROJECT_ROOT}/data}"
export WF_REFERENCE_ROOT="${WF_REFERENCE_ROOT:-${WF_DATA_ROOT}/references}"
export WF_TOOLS_ROOT="${WF_TOOLS_ROOT:-${WF_PROJECT_ROOT}/external}"
export WF_RESULTS_ROOT="${WF_RESULTS_ROOT:-${WF_PROJECT_ROOT}/processed}"
export WF_MANUSCRIPT_DIR="${WF_MANUSCRIPT_DIR:-${WF_PROJECT_ROOT}/manuscript}"
unset _wf_config_dir
