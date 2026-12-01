#!/bin/bash

export X509_USER_PROXY="/afs/cern.ch/user/k/kakang/tmp/x509up_u158898"

# The worker nodes' own CA bundle (/etc/grid-security/certificates, 883 certs) cannot
# verify the IIHE server certificate, so GSI fails with
#   Secgsi: ErrParseBuffer: unknown CA: cannot verify server certificate
# and xrootd reports "Auth failed: No protocols left to try". That message names the
# client credential, but the proxy is fine -- it is the server cert that cannot be
# checked. The CVMFS bundle (1050 certs) has the missing CA.
# Verified 2026-09-02 on the PAT side (same run.sh structure); see PAT/run.sh.
export X509_CERT_DIR=/cvmfs/grid.cern.ch/etc/grid-security/certificates

# CMSSW_12_4_14_patch3 is el8 and the workers are el9, so the job runs inside cmssw-el8 (separate inner
# script file because cmssw-el8 re-quotes an inline command string).
/cvmfs/cms.cern.ch/common/cmssw-el8 -- "/afs/cern.ch/work/k/kakang/H2DW/CMSSW_12_4_14_patch3/src/Simulation/AODSIM/run_inner.sh" "$@"
exit $?
