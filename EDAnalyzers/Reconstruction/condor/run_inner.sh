#!/bin/bash
# Runs inside the cmssw-el8 container (invoked by run.sh, same arguments). Prints to stdout;
# run.sh redirects everything to the job log.
export SCRAM_ARCH=el8_amd64_gcc11

OUTDIR=$1
GROUPSIZE=$2
JOBID=$3
SAMPLE=$4
YEAR=$5
SS=$6
TUPLIZER=$7
FILELIST=$8

OUTFILE="${OUTDIR}/output_${JOBID}.root"
CFGFILE="/afs/cern.ch/work/k/kakang/H2DW/CMSSW_13_0_13/src/EDAnalyzers/Reconstruction/test/NANO_H_phipimu.py"

source /cvmfs/cms.cern.ch/cmsset_default.sh
cd /afs/cern.ch/work/k/kakang/H2DW/CMSSW_13_0_13/src/
eval `scramv1 runtime -sh`
voms-proxy-info -all -file "$X509_USER_PROXY"

cmsRun "${CFGFILE}" SAMPLE="${SAMPLE}" YEAR="${YEAR}" JOBID="${JOBID}" GROUPSIZE="${GROUPSIZE}" \
    SS="${SS}" TUPLIZER="${TUPLIZER}" NTHREADS=2 FILELIST="${FILELIST}" \
    OUTFILE="file:${OUTFILE}"
CMSRUN_STATUS=$?

# Keep the (possibly partial) output on failure as evidence -- do not rm.
exit $CMSRUN_STATUS
