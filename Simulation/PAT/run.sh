#!/bin/bash

export X509_USER_PROXY="/afs/cern.ch/user/k/kakang/tmp/x509up_u158898"

# The worker nodes' own CA bundle (/etc/grid-security/certificates, 883 certs) cannot
# verify the IIHE server certificate, so GSI fails with
#   Secgsi: ErrParseBuffer: unknown CA: cannot verify server certificate
# and xrootd reports "Auth failed: No protocols left to try". That message names the
# client credential, but the proxy is fine -- it is the server cert that cannot be
# checked. The CVMFS bundle (1050 certs) has the missing CA.
# Verified 2026-09-02 on one worker node: the same xrdfs command failed with the
# default CA dir and listed the directory with this one; a full PAT job then ran to
# completion (exit 0, 166 MB output, log uploaded).
export X509_CERT_DIR=/cvmfs/grid.cern.ch/etc/grid-security/certificates

# CMSSW_13_0_13 is el8 and the workers are el9, so the job runs inside cmssw-el8 (separate inner
# script file because cmssw-el8 re-quotes an inline command string).
/cvmfs/cms.cern.ch/common/cmssw-el8 -- "/afs/cern.ch/work/k/kakang/H2DW/CMSSW_13_0_13/src/Simulation/PAT/run_inner.sh" "$@"
exit $?
