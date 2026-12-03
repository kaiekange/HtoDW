"""Submit custom-NanoAOD production jobs for 2024 MC (CMSSW_15_0_2). Copied from 13_0_13
condor/condor_submit.py and reduced to the 2024 samples.

    python3 condor_submit.py WMu0 2024 --gentag          # WtoMuNu-2Jets 0J, GenTag tuplizer
    python3 condor_submit.py WMu1 2024 --gentag --ss     # same-sign-pi control region
    python3 condor_submit.py WMu2 2024 --gentag --njobs 1  # smoke test: only the first job

The DAS file list is dumped ONCE into das/<sample>_<year>.txt (frozen) and written to
filelists/<sample>_<year>.txt as root:// URLs. Each job slices it by JOBID/GROUPSIZE.
Input redirector: cms-xrd-global.cern.ch for all MC (user 2026-12-03; the infn redirector sent
2023 jobs to a Lisbon replica that answered permission denied).
Output: root files on T2_BE_IIHE (copied by run_inner.sh with the release's xrdcp), job logs
on EOS (<EOS_BASE>/MC/<year>/<sample dir>/log).
"""
import argparse
import math
import os
import subprocess

GROUPSIZE = 10  # PAT files per job; 2-thread nano ~1 min/file + ~2 min startup

HERE = os.path.dirname(os.path.abspath(__file__))
ERA = ["2024"]
REDIRECTOR = "root://cms-xrd-global.cern.ch/"
# Central MC, GenTag tuplizer only (OS and SS).
# sample key -> (output dir base, {year: DAS dataset}). The file list is dumped from DAS
# ONCE into das/<sample>_<year>.txt and reused, so a resubmission slices the same list.
# W+jets 2024 is split by lepton flavour; the output dir names follow the DAS primary dataset
# with hyphens dropped (WtoMuNu2Jets_<bin>), like WtoLNu2Jets_<bin> in 2022/2023.
_CAMPAIGN24 = "RunIII2024Summer24MiniAODv6-150X_mcRun3_2024_realistic_v2-{}/MINIAODSIM"
CENTRAL = {}
for _jb in ("0J", "1J", "2J"):
    CENTRAL[f"WMu{_jb[0]}"] = (f"WtoMuNu2Jets_{_jb}", {
        "2024": f"/WtoMuNu-2Jets_Bin-{_jb}_TuneCP5_13p6TeV_amcatnloFXFX-pythia8/" + _CAMPAIGN24.format("v2")})
EOS_BASE = "/eos/home-k/kakang/H2DW/Analysis/NanoMVA"      # job logs
IIHE_BASE = "root://maite.iihe.ac.be//store/user/kakang/H2DW/Analysis/NanoMVA"  # root outputs


def build_filelist(sample, year):
    """Write filelists/<sample>_<year>.txt (root:// URLs, numeric order) and return its path."""
    os.makedirs(f"{HERE}/filelists", exist_ok=True)
    out = f"{HERE}/filelists/{sample}_{year}.txt"

    dataset = CENTRAL[sample][1][year]
    dump = f"{HERE}/das/{sample}_{year}.txt"
    if not os.path.exists(dump):
        lfns = subprocess.check_output(
            ["dasgoclient", f"-query=file dataset={dataset}"]).decode().split()
        if not lfns:
            raise SystemExit(f"dasgoclient returned no files for {dataset}")
        os.makedirs(f"{HERE}/das", exist_ok=True)
        with open(dump, "w") as fh:
            fh.write("\n".join(sorted(lfns)) + "\n")
    with open(dump) as fh:
        urls = [REDIRECTOR + ln.strip() for ln in fh if ln.strip()]

    with open(out, "w") as fh:
        fh.write("\n".join(urls) + "\n")
    print(f"{out}: {len(urls)} files")
    return out, len(urls)


def out_subdir(sample, ss, gentag):
    base = f"{CENTRAL[sample][0]}_H_phipimu"
    if gentag:
        base += "_GenTag"
    if ss:
        base += "_SS"
    return base


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("sample", choices=list(CENTRAL))
    ap.add_argument("year", choices=ERA)
    ap.add_argument("--ss", action="store_true", help="same-sign-pi control region")
    ap.add_argument("--gentag", action="store_true", help="HDsPhiPiMuGenTagProducer")
    ap.add_argument("--njobs", type=int, default=0, help="override job count (smoke test)")
    ap.add_argument("--first", type=int, default=None, help="first JOBID of a batch (inclusive)")
    ap.add_argument("--last", type=int, default=None, help="last JOBID of a batch (inclusive)")
    ap.add_argument("--jobids", default=None, help="comma-separated JOBIDs to (re)submit, e.g. 216,161")
    ap.add_argument("--flavour", default="workday", help='+JobFlavour (workday=8h, tomorrow=1d)')
    args = ap.parse_args()

    if not args.gentag:
        raise SystemExit("central MC is produced with the GenTag tuplizer only: pass --gentag")
    filelist, nfiles = build_filelist(args.sample, args.year)
    njobs = args.njobs or math.ceil(nfiles / GROUPSIZE)

    sub = out_subdir(args.sample, args.ss, args.gentag)
    outdir = f"{IIHE_BASE}/MC/{args.year}/{sub}"      # created by xrdcp --path in the job
    logdir = f"{EOS_BASE}/MC/{args.year}/{sub}/log"
    os.makedirs(logdir, exist_ok=True)
    os.makedirs(f"{HERE}/condor_logs", exist_ok=True)

    ss = "1" if args.ss else "0"
    tup = "gentag" if args.gentag else "nominal"
    batch = out_subdir(args.sample, args.ss, args.gentag) + f"_{args.year}"
    sched_log = f"{HERE}/condor_logs/HTCondor_{batch}.log"
    batched = args.first is not None or args.jobids is not None
    # a batched submission appends to the scheduler log; only the first batch starts it fresh
    if os.path.exists(sched_log) and (not batched or args.first == 0):
        os.remove(sched_log)
    if args.jobids:
        ids = [int(x) for x in args.jobids.split(",") if x.strip() != ""]
        for i in ids:
            if not 0 <= i < njobs:
                raise SystemExit(f"JOBID {i} outside 0..{njobs - 1}")
        jobid, queue = "$(JOBID)", "queue JOBID in (" + " ".join(str(i) for i in ids) + ")"
    elif batched:
        last = min(args.last, njobs - 1)
        if args.first > last:
            raise SystemExit(f"--first {args.first} beyond last job {njobs - 1}")
        jobid, queue = "$(JOBID)", "queue JOBID in (" + " ".join(str(i) for i in range(args.first, last + 1)) + ")"
    else:
        jobid, queue = "$(Process)", f"queue {njobs}"

    submit = f"""
executable = {HERE}/run.sh
arguments = {outdir} {GROUPSIZE} {jobid} {args.sample} {args.year} {ss} {tup} {filelist} {logdir}
log = {sched_log}
JobBatchName = {batch}
request_cpus = 2
request_memory = 4G
request_disk = 2G
+JobFlavour = "{args.flavour}"
notify_user = kai.kang@cern.ch
notification = error
max_retries = 1
should_transfer_files = NO
{queue}
"""
    print(submit)
    subprocess.run(["condor_submit"], input=submit.encode(), check=True)


if __name__ == "__main__":
    main()
