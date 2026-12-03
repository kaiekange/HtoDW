#!/bin/bash
# Custom NanoAOD production worker (2024 MC, CMSSW_15_0_2). One output file per job.
#   run.sh <OUTDIR> <GROUPSIZE> <JOBID> <SAMPLE> <YEAR> <SS> <TUPLIZER> <FILELIST> <LOGDIR>
# OUTDIR is a root:// URL on T2_BE_IIHE; LOGDIR is on EOS.

export X509_USER_PROXY="/afs/cern.ch/user/k/kakang/tmp/x509up_u158898"
# Worker /etc/grid-security has fewer CAs than CVMFS; without this xrootd can fail to verify
# the SERVER cert and report "Auth failed: No protocols left to try" (not a proxy problem).
export X509_CERT_DIR=/cvmfs/grid.cern.ch/etc/grid-security/certificates

JOBID=$3
LOGDIR=$9

LOGFILE="${LOGDIR}/run_${JOBID}.log"
rm -f "$LOGFILE"
# No pre-rm of the IIHE output here: outside the container only the system xrootd (5.9.8) is
# available, which fails the GSI handshake with IIHE. run_inner.sh overwrites it (xrdcp -f).

# CMSSW_15_0_2 is el8 and the workers are el9, so cmsRun runs inside cmssw-el8. Separate
# inner script file because cmssw-el8 re-quotes an inline command string (single quotes break).
/cvmfs/cms.cern.ch/common/cmssw-el8 -- "/afs/cern.ch/work/k/kakang/H2DW/CMSSW_15_0_2/src/EDAnalyzers/Reconstruction/condor/run_inner.sh" "$@" \
    &> "${LOGFILE}"
exit $?
