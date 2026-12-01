"""Submit custom-NanoAOD production jobs.

    python3 condor_submit.py DsW 2022                 # signal, GROUPSIZE PAT files per job
    python3 condor_submit.py DsstW 2022EE
    python3 condor_submit.py WJ1 2022 --gentag        # W+jets 1-jet bin, GenTag tuplizer
    python3 condor_submit.py WJ1 2022 --ss            # same-sign-pi control region
    python3 condor_submit.py TTto2L2Nu 2022 --gentag  # ttbar dilepton, GenTag tuplizer (add --ss for SS)
    python3 condor_submit.py DY1J 2022EE --gentag     # DY 1-jet bin, GenTag tuplizer (add --ss for SS)
    python3 condor_submit.py TTtoLNu2Q_ext1 2022 --gentag --ss  # ttbar ext1 extension, SS
    python3 condor_submit.py DsW 2022 --njobs 1       # smoke test: only the first job

The input file list is resolved HERE (on lxplus, where xrootd tools work) and written to
filelists/<sample>_<year>.txt as root:// URLs, numerically ordered. Each job slices it by
JOBID/GROUPSIZE. Re-run this to pick up files that finished since (private signal
productions may still be growing) -- same model as the static W+jets dumps.
"""
import argparse
import math
import os
import re
import subprocess

GROUPSIZE = 10  # PAT files per job; 2-thread nano ~1 min/file + ~2 min startup

HERE = os.path.dirname(os.path.abspath(__file__))
ERA = {
    "2022":   dict(ver="20260717", patyear="2022"),
    "2022EE": dict(ver="20260825", patyear="2022EE"),
    # 2023 central MC only (W+jets so far); no private signal production -> ver=None.
    "2023":     dict(ver=None, patyear=None),
    "2023BPix": dict(ver=None, patyear=None),
}
SIGNAL_DAS = {"DsW": "ggHtoDsW_phipi", "DsstW": "ggHtoDsstW_phipi"}
WJ_BIN = {"WJ0": "0J", "WJ1": "1J", "WJ2": "2J"}
WJ_FILELIST_DIR = f"{HERE}/das"  # static DAS dumps, filelist_<bin>_<year>.txt
# Central-MC sub-dominant backgrounds (ttbar, DY), GenTag tuplizer only (OS and SS).
# sample key -> (output dir base, {year: DAS dataset}). The file list is dumped from DAS
# ONCE into das/<sample>_<year>.txt and reused, so a resubmission slices the same list.
_TT = "_TuneCP5_13p6TeV_powheg-pythia8/"
_DY = "/DYto2L-2Jets_MLL-50_{}_TuneCP5_13p6TeV_amcatnloFXFX-pythia8/"
_PRE, _POST = ("Run3Summer22MiniAODv4-130X_mcRun3_2022_realistic_v5-{}/MINIAODSIM",
               "Run3Summer22EEMiniAODv4-130X_mcRun3_2022_realistic_postEE_v6-{}/MINIAODSIM")
CENTRAL = {
    # Names follow the DAS primary dataset with hyphens dropped, like WtoLNu2Jets_<bin>.
    "TTto2L2Nu": ("TTto2L2Nu", {"2022": "/TTto2L2Nu" + _TT + _PRE.format("v2"),
                                "2022EE": "/TTto2L2Nu" + _TT + _POST.format("v2")}),
    "TTtoLNu2Q": ("TTtoLNu2Q", {"2022": "/TTtoLNu2Q" + _TT + _PRE.format("v2"),
                                "2022EE": "/TTtoLNu2Q" + _TT + _POST.format("v2")}),
}
# ttbar _ext1 extensions (same process, more events). Own sample key and output dir, NOT
# appended to the nominal file list: a job slices [JOBID*GROUPSIZE, +GROUPSIZE), so
# appending would change the file slice of the last, already-produced nominal job.
# Downstream the nominal and ext1 dirs must share ONE normalization denominator.
_PRE_EXT, _POST_EXT = (_PRE.replace("_v5-", "_v5_ext1-"), _POST.replace("_v6-", "_v6_ext1-"))
for _tt in ("TTto2L2Nu", "TTtoLNu2Q"):
    CENTRAL[f"{_tt}_ext1"] = (f"{_tt}_ext1", {"2022": f"/{_tt}" + _TT + _PRE_EXT.format("v2"),
                                              "2022EE": f"/{_tt}" + _TT + _POST_EXT.format("v2")})
for _jb in ("0J", "1J", "2J"):
    CENTRAL[f"DY{_jb}"] = (f"DYto2L2Jets_{_jb}", {"2022": _DY.format(_jb) + _PRE.format("v3"),
                                                  "2022EE": _DY.format(_jb) + _POST.format("v3")})
# 2023 (Run3Summer23 preBPix / Run3Summer23BPix): same primary datasets as 2022, so the 2022
# cross sections apply. Processing versions differ per dataset -> spelled out, no template.
_PRE23 = "Run3Summer23MiniAODv4-130X_mcRun3_2023_realistic_v14-{}/MINIAODSIM"
_POST23 = "Run3Summer23BPixMiniAODv4-130X_mcRun3_2023_realistic_postBPix_v2-{}/MINIAODSIM"
for _key, _pd, _v23, _v23b in (("TTto2L2Nu", "/TTto2L2Nu" + _TT, "v2", "v3"),
                               ("TTtoLNu2Q", "/TTtoLNu2Q" + _TT, "v2", "v3"),
                               ("DY0J", _DY.format("0J"), "v4", "v4"),
                               ("DY1J", _DY.format("1J"), "v4", "v4"),
                               ("DY2J", _DY.format("2J"), "v4", "v5")):
    CENTRAL[_key][1]["2023"] = _pd + _PRE23.format(_v23)
    CENTRAL[_key][1]["2023BPix"] = _pd + _POST23.format(_v23b)
EOS_BASE = "/eos/home-k/kakang/H2DW/Analysis/NanoMVA"


def build_filelist(sample, year):
    """Write filelists/<sample>_<year>.txt (root:// URLs, numeric order) and return its path."""
    era = ERA[year]
    os.makedirs(f"{HERE}/filelists", exist_ok=True)
    out = f"{HERE}/filelists/{sample}_{year}.txt"

    if sample in SIGNAL_DAS:
        if era["ver"] is None:
            raise SystemExit(f"no private signal production for {year}")
        patdir = f"/store/user/kakang/Analysis/{SIGNAL_DAS[sample]}/{era['ver']}/Simulation/PAT/{era['patyear']}"
        ls_out = subprocess.check_output(["xrdfs", "maite.iihe.ac.be", "ls", patdir]).decode()
        idx = sorted(int(m) for m in re.findall(r"output_(\d+)\.root", ls_out))
        urls = [f"root://maite.iihe.ac.be/{patdir}/output_{i}.root" for i in idx]
    elif sample in WJ_BIN:
        src = f"{WJ_FILELIST_DIR}/filelist_{WJ_BIN[sample]}_{year}.txt"
        with open(src) as fh:
            urls = ["root://xrootd-cms.infn.it/" + ln.strip() for ln in fh if ln.strip()]
    elif sample in CENTRAL:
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
            urls = ["root://xrootd-cms.infn.it/" + ln.strip() for ln in fh if ln.strip()]
    else:
        raise SystemExit(f"unknown sample {sample!r}")

    with open(out, "w") as fh:
        fh.write("\n".join(urls) + "\n")
    print(f"{out}: {len(urls)} files")
    return out, len(urls)


def out_subdir(sample, ss, gentag):
    if sample in SIGNAL_DAS:
        base = f"Signal_{sample}_H_phipimu"
    elif sample in CENTRAL:
        base = f"{CENTRAL[sample][0]}_H_phipimu"
    else:
        base = f"WtoLNu2Jets_{WJ_BIN[sample]}_H_phipimu"
    if gentag:
        base += "_GenTag"
    if ss:
        base += "_SS"
    return base


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("sample", choices=list(SIGNAL_DAS) + list(WJ_BIN) + list(CENTRAL))
    ap.add_argument("year", choices=list(ERA))
    ap.add_argument("--ss", action="store_true", help="same-sign-pi control region")
    ap.add_argument("--gentag", action="store_true", help="HDsPhiPiMuGenTagProducer")
    ap.add_argument("--njobs", type=int, default=0, help="override job count (smoke test)")
    ap.add_argument("--first", type=int, default=None, help="first JOBID of a batch (inclusive)")
    ap.add_argument("--last", type=int, default=None, help="last JOBID of a batch (inclusive)")
    ap.add_argument("--jobids", default=None, help="comma-separated JOBIDs to (re)submit, e.g. 216,161")
    ap.add_argument("--flavour", default="workday", help='+JobFlavour (workday=8h, tomorrow=1d)')
    args = ap.parse_args()

    if args.sample in CENTRAL and not args.gentag:
        raise SystemExit("ttbar/DY are produced with the GenTag tuplizer only: pass --gentag")
    filelist, nfiles = build_filelist(args.sample, args.year)
    njobs = args.njobs or math.ceil(nfiles / GROUPSIZE)

    outdir = f"{EOS_BASE}/MC/{args.year}/{out_subdir(args.sample, args.ss, args.gentag)}"
    os.makedirs(outdir, exist_ok=True)
    os.makedirs(outdir + "/log", exist_ok=True)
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
arguments = {outdir} {GROUPSIZE} {jobid} {args.sample} {args.year} {ss} {tup} {filelist}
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
