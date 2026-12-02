#!/bin/bash
# HTCondor executable for normalization.py -- one job per <era>/<sample dir>.
#   run_normalization.sh <era>/<sample dir>
set -euo pipefail

TARGET=${1:?usage: run_normalization.sh <era>/<sample dir>}
REPO=/afs/cern.ch/work/k/kakang/H2DW/Corrections
mkdir -p "${REPO}/condor/condor_logs/normalization"

/cvmfs/cms.cern.ch/common/cmssw-el9 -- "${REPO}/condor/run_normalization_inner.sh" "${TARGET}" \
    &> "${REPO}/condor/condor_logs/normalization/${TARGET//\//__}.log"
