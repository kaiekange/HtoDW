#!/bin/bash
# HTCondor executable for check_data_outputs.py -- one job per CRAB task.
#   run_check_data_outputs.sh <year> <task>
# System python3 + ROOT (no cmsenv): reads EOS through FUSE only.
set -euo pipefail

YEAR=${1:?usage: run_check_data_outputs.sh <year> <task>}
TASK=${2:?usage: run_check_data_outputs.sh <year> <task>}
MACROS=/afs/cern.ch/work/k/kakang/H2DW/CMSSW_15_0_5/src/analysis/macros
LOGDIR="${MACROS}/condor_logs/check_data_outputs/${YEAR}"
mkdir -p "${LOGDIR}"

python3 -u "${MACROS}/check_data_outputs.py" check --year="${YEAR}" "${TASK}" &> "${LOGDIR}/${TASK}.log"
