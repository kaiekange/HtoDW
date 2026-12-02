#!/bin/bash
# Runs inside the cmssw-el9 container (invoked by run_normalization.sh).
set -euo pipefail

TARGET=${1:?usage: run_normalization_inner.sh <era>/<sample dir>}
REPO=/afs/cern.ch/work/k/kakang/H2DW/Corrections

source /cvmfs/cms.cern.ch/cmsset_default.sh
cd /afs/cern.ch/work/k/kakang/H2DW/CMSSW_15_0_5/src
eval `scramv1 runtime -sh`
python3 "${REPO}/corrections/normalization.py" "${TARGET}"
