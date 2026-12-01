#!/bin/bash
# Runs inside the cmssw-el8 container (invoked by run.sh, same arguments).

MODE=$1
INDIR=$2
OUTDIR=$3
JOBID=$4

infile="${INDIR}/output_${JOBID}.root"
outfile="${OUTDIR}/output_${JOBID}.root"
logfile="${OUTDIR}/log/run_${JOBID}.log"
xrdfs maite.iihe.ac.be rm -f $outfile
xrdfs maite.iihe.ac.be rm -f $logfile

tmplog="/afs/cern.ch/work/k/kakang/H2DW/CMSSW_12_4_14_patch3/src/Simulation/AODSIM/tmp/run_${MODE}_${JOBID}.log"

source /cvmfs/cms.cern.ch/cmsset_default.sh
cd /afs/cern.ch/work/k/kakang/H2DW/CMSSW_12_4_14_patch3/src/
cmsenv
voms-proxy-info -all -file $X509_USER_PROXY
cmsRun "/afs/cern.ch/work/k/kakang/H2DW/CMSSW_12_4_14_patch3/src/Simulation/AODSIM/AODSIM_${MODE}_cfg.py" "root://maite.iihe.ac.be/${infile}" "root://maite.iihe.ac.be/${outfile}" &> ${tmplog}
CMSRUN_STATUS=$?

# Delete the local copy only once the upload has succeeded. Deleting it
# unconditionally destroys the evidence in exactly the case where it is needed: a job
# that cannot reach the storage writes no output AND uploads no log, so the only
# record of why it died was this file. That is how 147 AODSIM failures on 2026-09-02
# ended up undiagnosable. A leftover file here means "this job failed, look at me".
xrdcp -f ${tmplog} root://maite.iihe.ac.be/${logfile} && rm -f ${tmplog}

exit ${CMSRUN_STATUS}
