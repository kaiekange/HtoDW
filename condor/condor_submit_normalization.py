"""Submit HTCondor jobs running normalization.py, one job per <era>/<sample dir>.

    python3 condor_submit_normalization.py <era>/<sample dir> [...]
    e.g. python3 condor_submit_normalization.py 2023/DYto2L2Jets_0J_H_phipimu_GenTag

Run from this directory (the executable and condor_logs/ are relative paths); one scheduler
log per target under condor_logs/, job output under condor_logs/normalization/.
"""
import os
import subprocess
import sys

if len(sys.argv) < 2:
    sys.exit(__doc__)
os.makedirs("condor_logs/normalization", exist_ok=True)

for target in sys.argv[1:]:
    tag = target.strip("/").replace("/", "__")
    scheduler_log = f"condor_logs/HTCondor_normalization_{tag}.log"
    if os.path.exists(scheduler_log):
        os.remove(scheduler_log)
    submit_description = f"""
executable = run_normalization.sh
arguments = {target}
log = {scheduler_log}
JobBatchName = normalization_{tag}
request_cpus = 1
request_memory = 2G
request_disk = 200M
+JobFlavour = "longlunch"
notify_user = kai.kang@cern.ch
notification = error
max_retries = 1
should_transfer_files = NO
queue 1
"""
    print(f"Submitting normalization job for {target}")
    subprocess.run(["condor_submit"], input=submit_description.encode())
