#!/bin/bash
# Runs inside the cmssw-el8 container (invoked by run.sh, same arguments). Prints to stdout;
# run.sh redirects everything to the job log.
export SCRAM_ARCH=el8_amd64_gcc12

OUTDIR=$1
GROUPSIZE=$2
JOBID=$3
SAMPLE=$4
YEAR=$5
SS=$6
TUPLIZER=$7
FILELIST=$8

# cmsRun writes to the local job scratch; the release's xrdcp (xrootd 5.7.2, works with IIHE)
# then copies it to T2_BE_IIHE.
SCRATCH="${_CONDOR_SCRATCH_DIR:-$PWD}"
LOCALFILE="${SCRATCH}/output_${JOBID}.root"
OUTFILE="${OUTDIR}/output_${JOBID}.root"
CFGFILE="/afs/cern.ch/work/k/kakang/H2DW/CMSSW_15_0_2/src/EDAnalyzers/Reconstruction/test/NANO_H_phipimu.py"
echo "host $(hostname)  scratch ${SCRATCH}  out ${OUTFILE}"

source /cvmfs/cms.cern.ch/cmsset_default.sh
cd /afs/cern.ch/work/k/kakang/H2DW/CMSSW_15_0_2/src/
eval `scramv1 runtime -sh`
voms-proxy-info -all -file "$X509_USER_PROXY"

cmsRun "${CFGFILE}" SAMPLE="${SAMPLE}" YEAR="${YEAR}" JOBID="${JOBID}" GROUPSIZE="${GROUPSIZE}" \
    SS="${SS}" TUPLIZER="${TUPLIZER}" NTHREADS=2 FILELIST="${FILELIST}" \
    OUTFILE="file:${LOCALFILE}"
CMSRUN_STATUS=$?
if [ ${CMSRUN_STATUS} -ne 0 ]; then
    echo "cmsRun failed with ${CMSRUN_STATUS}; nothing copied"
    exit ${CMSRUN_STATUS}
fi

xrdcp -f --path "${LOCALFILE}" "${OUTFILE}"
XRDCP_STATUS=$?
if [ ${XRDCP_STATUS} -ne 0 ]; then
    echo "xrdcp to IIHE failed with ${XRDCP_STATUS}"
    exit 90
fi
rm -f "${LOCALFILE}"
echo "copied to ${OUTFILE}"
exit 0
