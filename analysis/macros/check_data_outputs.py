"""Integrity check of CRAB data nano outputs: one record per job index 1..N of each task.

    python3 check_data_outputs.py submit --year=2024 [--tasks=A,B]   # one condor job per task
    python3 check_data_outputs.py check  --year=2024 <task>          # worker (what condor runs)
    python3 check_data_outputs.py report --year=2024                 # summary over all tasks

<task> is the CRAB request name without the crab_ prefix, e.g. Muon0_Run2024H_NanoH_phipimu.

Per job index i (file nano_i.root, log cmsRun_i.log.tar.gz, both under <ts>/<i//1000:04d>/):
  root : opens, not zombie, not kRecovered; Events/LuminosityBlocks/Runs exist; every entry of
         all three trees reads back > 0 bytes (decompresses every basket).
  log  : tarball readable; FJR has no <FrameworkError>/<SkippedFile>; stdout has no
         'Fatal Exception'/'FileReadError'; sum of FJR <InputFile><EventsRead> == stdout
         'TrigReport Events total'; FJR output <File><TotalEvents> == nano Events entries and its
         (run, lumi) set == nano LuminosityBlocks (the log and the file are from the same attempt).
N is taken from three sources (crab.log, number of log tarballs, highest nano index); any
disagreement is reported. A failure to list the task directory exits non-zero (never "0 bad").

Output (condor_logs/check_data_outputs/<year>/): <task>.json (summary + problems per job) and
<task>_lumis.json (processed (run, lumi) in CMS compact JSON, for the later golden check).
"""

import ast
import glob
import json
import os
import re
import subprocess
import sys
import tarfile
import xml.etree.ElementTree as ET

YEARS = {
    "2024": dict(
        crab="/afs/cern.ch/work/k/kakang/H2DW/CMSSW_15_0_2/src/EDAnalyzers/Reconstruction/crab",
        eos="/eos/home-k/kakang/H2DW/Analysis/NanoMVA/Data/2024"),
}
HERE = os.path.dirname(os.path.abspath(__file__))
USAGE = __doc__.split("\n\n")[1]


def outdir(year):
    return f"{HERE}/condor_logs/check_data_outputs/{year}"


def tasks_of(year):
    ds = sorted(glob.glob(f"{YEARS[year]['crab']}/crab_*"))
    ds = [os.path.basename(d)[len("crab_"):] for d in ds if os.path.isdir(d)]
    if not ds:
        sys.exit(f"no crab_* task dirs under {YEARS[year]['crab']}")
    return ds


def n_from_crablog(path):
    """(N from the last 'crab status' (x/N), N from the server tm_num_jobs) -- either may be None."""
    n_status = n_server = None
    with open(path, errors="replace") as f:
        for line in f:
            for m in re.finditer(r"\((\d+)/(\d+)\)", line):
                n_status = int(m.group(2))
            if "'tm_num_jobs'" in line and "'result'" in line:
                try:
                    d = ast.literal_eval(line[line.index("{"):].strip())
                    v = d["result"][d["desc"]["columns"].index("tm_num_jobs")]
                    if v not in (None, "None"):
                        n_server = int(v)
                except (ValueError, SyntaxError, KeyError, IndexError):
                    pass
    return n_status, n_server


def lumis_of_runs(elem):
    """{(run, lumi)} from a FJR <Runs> element."""
    out = set()
    if elem is None:
        return out
    for r in elem.findall("Run"):
        for ls in r.findall("LumiSection"):
            out.add((int(r.get("ID")), int(ls.get("ID"))))
    return out


def check_root(path, ROOT):
    """(problems, n_events, {(run, lumi)})"""
    probs, nev, lumis = [], None, set()
    f = ROOT.TFile.Open(path)
    try:
        if not f or f.IsZombie():
            return ["root: cannot open / zombie"], None, lumis
        if f.TestBit(ROOT.TFile.kRecovered):
            probs.append("root: kRecovered (not closed properly)")
        for name in ("Events", "LuminosityBlocks", "Runs"):
            t = f.Get(name)
            if not t:
                probs.append(f"root: no {name} tree")
                continue
            n = t.GetEntries()
            bad = [j for j in range(n) if t.GetEntry(j) <= 0]
            if bad:
                probs.append(f"root: {name} {len(bad)}/{n} entries unreadable (first {bad[0]})")
            if name == "Events":
                nev = n
            elif name == "LuminosityBlocks" and not bad:
                for j in range(n):
                    t.GetEntry(j)
                    lumis.add((int(t.run), int(t.luminosityBlock)))
    finally:
        if f:
            f.Close()
    return probs, nev, lumis


def check_log(path, i):
    """(problems, fjr_out_events, fjr_out_lumis)"""
    probs, out_ev, out_lumis = [], None, set()
    with tarfile.open(path) as tf:
        names = tf.getnames()
        fjr_n = [n for n in names if os.path.basename(n) == f"FrameworkJobReport-{i}.xml"]
        std_n = [n for n in names if os.path.basename(n) == f"cmsRun-stdout-{i}.log"]
        if len(fjr_n) != 1 or len(std_n) != 1:
            return [f"log: unexpected members {names}"], None, out_lumis
        fjr = ET.fromstring(tf.extractfile(fjr_n[0]).read())
        stdout = tf.extractfile(std_n[0]).read().decode(errors="replace")
    for tag in ("FrameworkError", "SkippedFile"):
        if fjr.findall(f".//{tag}"):
            probs.append(f"log: FJR has <{tag}>")
    for pat in ("Fatal Exception", "FileReadError"):
        if pat in stdout:
            probs.append(f"log: stdout has '{pat}'")
    read = sum(int(e.findtext("EventsRead")) for e in fjr.findall("InputFile"))
    m = re.findall(r"TrigReport Events total = (\d+)", stdout)
    if len(m) != 1:
        probs.append(f"log: {len(m)} 'TrigReport Events total' lines")
    elif int(m[0]) != read:
        probs.append(f"log: TrigReport total {m[0]} != sum EventsRead {read}")
    files = fjr.findall("File")
    if len(files) != 1:
        probs.append(f"log: {len(files)} output <File> in FJR")
    else:
        out_ev = int(files[0].findtext("TotalEvents"))
        out_lumis = lumis_of_runs(files[0].find("Runs"))
    return probs, out_ev, out_lumis


def compact(lumis):
    out = {}
    for run, ls in sorted(lumis):
        rng = out.setdefault(str(run), [])
        if rng and rng[-1][1] == ls - 1:
            rng[-1][1] = ls
        elif not (rng and rng[-1][1] == ls):
            rng.append([ls, ls])
    return out


def do_check(year, task):
    import ROOT
    ROOT.gErrorIgnoreLevel = ROOT.kWarning
    pd = task.split("_")[0]
    base = f"{YEARS[year]['eos']}/{pd}/{task}"
    ts = sorted(os.listdir(base))                     # raises (non-zero exit) if listing fails
    if len(ts) != 1:
        sys.exit(f"{base}: expected 1 timestamp dir, got {ts}")
    top = f"{base}/{ts[0]}"
    roots, logs, stray = {}, {}, []
    for sub in sorted(os.listdir(top)):
        for fn in os.listdir(f"{top}/{sub}"):
            m = re.fullmatch(r"nano_(\d+)\.root", fn)
            if m:
                roots[int(m.group(1))] = f"{top}/{sub}/{fn}"
            elif fn != "log":
                stray.append(f"{sub}/{fn}")
        logdir = f"{top}/{sub}/log"
        if os.path.isdir(logdir):
            for fn in os.listdir(logdir):
                m = re.fullmatch(r"cmsRun_(\d+)\.log\.tar\.gz", fn)
                if m:
                    logs[int(m.group(1))] = f"{logdir}/{fn}"
                else:
                    stray.append(f"{sub}/log/{fn}")
    if not roots and not logs:
        sys.exit(f"{top}: no nano files and no logs found")

    n_status, n_server = n_from_crablog(f"{YEARS[year]['crab']}/crab_{task}/crab.log")
    n_cands = dict(crablog_status=n_status, crablog_server=n_server,
                   n_logs=len(logs), max_root_index=max(roots, default=0))
    known = {v for v in n_cands.values() if v}
    N = max(known)
    print(f"{task}: N candidates {n_cands} -> using {N}", flush=True)

    jobs, all_lumis, nev_tot = {}, set(), 0
    for i in range(1, N + 1):
        probs = []
        nev = out_ev = None
        lumis = out_lumis = set()
        sub = f"{i // 1000:04d}"
        if i not in roots:
            probs.append("root: missing")
        elif roots[i] != f"{top}/{sub}/nano_{i}.root":
            probs.append(f"root: in unexpected dir {roots[i]}")
        if i in roots:
            try:
                p, nev, lumis = check_root(roots[i], ROOT)
                probs += p
            except Exception as e:                     # noqa: BLE001 -- recorded, never skipped
                probs.append(f"root: exception {e!r}")
        if i not in logs:
            probs.append("log: missing")
        else:
            try:
                p, out_ev, out_lumis = check_log(logs[i], i)
                probs += p
            except Exception as e:                     # noqa: BLE001
                probs.append(f"log: exception {e!r}")
        if nev is not None and out_ev is not None and nev != out_ev:
            probs.append(f"cross: nano Events {nev} != FJR TotalEvents {out_ev}")
        if lumis and out_lumis and lumis != out_lumis:
            probs.append(f"cross: nano lumis ({len(lumis)}) != FJR output lumis ({len(out_lumis)})")
        if nev is not None:
            nev_tot += nev
        if all_lumis & lumis:
            probs.append(f"cross: {len(all_lumis & lumis)} lumis also in an earlier job")
        all_lumis |= lumis
        if probs:
            jobs[i] = probs
            print(f"  job {i}: {probs}", flush=True)
        if i % 200 == 0:
            print(f"  ... {i}/{N}", flush=True)
    extra = sorted(set(roots) - set(range(1, N + 1)))

    os.makedirs(outdir(year), exist_ok=True)
    summary = dict(task=task, dir=top, N=N, n_candidates=n_cands,
                   n_root=len(roots), n_log=len(logs), extra_indices=extra, stray=stray,
                   n_bad_jobs=len(jobs), bad_jobs=jobs, events=nev_tot, n_lumis=len(all_lumis))
    with open(f"{outdir(year)}/{task}.json", "w") as f:
        json.dump(summary, f, indent=1)
    with open(f"{outdir(year)}/{task}_lumis.json", "w") as f:
        json.dump(compact(all_lumis), f)
    print(f"{task}: DONE N={N} bad_jobs={len(jobs)} extra={extra} stray={stray} "
          f"events={nev_tot} lumis={len(all_lumis)}", flush=True)


def do_submit(year, only):
    tasks = tasks_of(year)
    if only:
        bad = [t for t in only if t not in tasks]
        if bad:
            sys.exit(f"--tasks: unknown {bad}")
        tasks = only
    os.makedirs(outdir(year), exist_ok=True)
    os.chdir(HERE)
    for t in tasks:
        submit_description = f"""
executable = run_check_data_outputs.sh
arguments = {year} {t}
log = condor_logs/check_data_outputs/{year}/HTCondor_{t}.log
JobBatchName = check_data_outputs_{year}
request_cpus = 1
request_memory = 2G
request_disk = 100M
+JobFlavour = "longlunch"
MY.WantOS = "el8"
notify_user = kai.kang@cern.ch
notification = error
max_retries = 1
should_transfer_files = NO
queue 1
"""
        print(f"Submitting {t}")
        subprocess.run(["condor_submit"], input=submit_description.encode(), check=True)


def do_report(year):
    tasks = tasks_of(year)
    missing, tot_bad, tot_N = [], 0, 0
    for t in tasks:
        p = f"{outdir(year)}/{t}.json"
        if not os.path.exists(p):
            missing.append(t)
            continue
        s = json.load(open(p))
        c = {k: v for k, v in s["n_candidates"].items() if v}
        flag = "" if len(set(c.values())) == 1 else f"  N DISAGREE {s['n_candidates']}"
        tot_bad += s["n_bad_jobs"]
        tot_N += s["N"]
        print(f"{t:42s} N={s['N']:5d} root={s['n_root']:5d} log={s['n_log']:5d} "
              f"bad={s['n_bad_jobs']:3d} events={s['events']} lumis={s['n_lumis']}{flag}"
              f"{'  extra=' + str(s['extra_indices']) if s['extra_indices'] else ''}"
              f"{'  stray=' + str(s['stray']) if s['stray'] else ''}")
        for i, probs in s["bad_jobs"].items():
            print(f"    job {i}: {'; '.join(probs)}")
    print(f"\nTOTAL jobs={tot_N} bad={tot_bad}  tasks checked {len(tasks) - len(missing)}/{len(tasks)}")
    if missing:
        print(f"NOT CHECKED (no report): {missing}")
        sys.exit(1)


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--") and "=" in a)
    year = opts.get("year")
    if not args or year not in YEARS:
        sys.exit(USAGE)
    mode = args[0]
    if mode == "check" and len(args) == 2:
        do_check(year, args[1])
    elif mode == "submit" and len(args) == 1:
        do_submit(year, [t for t in opts.get("tasks", "").split(",") if t])
    elif mode == "report" and len(args) == 1:
        do_report(year)
    else:
        sys.exit(USAGE)
