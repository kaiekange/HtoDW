#!/bin/bash
# Custom NanoAOD production worker. One output file per job.
#   run.sh <OUTDIR> <GROUPSIZE> <JOBID> <SAMPLE> <YEAR> <SS> <TUPLIZER> <FILELIST>

export X509_USER_PROXY="/afs/cern.ch/user/k/kakang/tmp/x509up_u158898"
# Worker /etc/grid-security has fewer CAs than CVMFS; without this xrootd can fail to verify
# the SERVER cert and report "Auth failed: No protocols left to try" (not a proxy problem).
export X509_CERT_DIR=/cvmfs/grid.cern.ch/etc/grid-security/certificates

OUTDIR=$1
JOBID=$3

OUTFILE="${OUTDIR}/output_${JOBID}.root"
LOGFILE="${OUTDIR}/log/run_${JOBID}.log"
rm -f "$OUTFILE" "$LOGFILE"

# CMSSW_13_0_13 is el8 and the workers are el9, so cmsRun runs inside cmssw-el8. Separate
# inner script file because cmssw-el8 re-quotes an inline command string (single quotes break).
/cvmfs/cms.cern.ch/common/cmssw-el8 -- "/afs/cern.ch/work/k/kakang/H2DW/CMSSW_13_0_13/src/EDAnalyzers/Reconstruction/condor/run_inner.sh" "$@" \
    &> "${LOGFILE}"
exit $?
