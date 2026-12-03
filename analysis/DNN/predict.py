"""Score every current Samples/ file with a trained DNN and write a copy with
score_dsmu added.

    python3 predict.py ssdata                 # score with the SS-data-trained model
    python3 predict.py wjets                  # score with the W+jets-trained model
    python3 predict.py ssdata 101             # score the seed-101 model
    python3 predict.py ssdata 101 --samples HtoDsW,HtoDsstW,Data
    python3 predict.py ssdata_f45 --year 2024 --samples Data_OS_merged

--year Y (2026-12-03): score Samples/<Y>/ (with the model trained on 2022) into
Prediction/<Y>/<name>.root -- also for --year 2022, so a re-score of the current 2022 skim never
overwrites the flat Prediction/<name>.root that the plain call (no --year) still writes. A
stage-2 key reads its stage-1 model's Prediction/<Y>/. Year-dependent inputs (b-tagger:
2022 PNet, 2023 ParT, 2024 UParT) are NOT harmonised -- the user accepts that for a first look.

The model directory is resolved from the same common.TRAININGS table the training
used, so the model, its scaler and its Prediction/ output can never be crossed.

--samples restricts scoring to a subset. It exists for the seed-spread study: each
seed's Prediction/ is ~2.8 GB on EOS, and reading the OS-sideband yield only needs
the two signals (to set the score quantiles) plus Data. Default is everything.

Both OS and SS variants are scored, and data as well as MC: the diagnostics need
the score distribution in the SS control region and in data sidebands, not just in
the samples the MVA was trained on.

The event selection (1 tight muon + b-jet veto) is deliberately NOT applied here --
every row gets a score and the selection is applied downstream, so a cut can be
revisited without re-scoring. Rows with non-finite features get score_dsmu = -777.
All input branches are copied through, so event_id survives into Prediction/ and
downstream plots can honour the training parity split.

The preprocessing chain (sentinel fix -> finite mask -> log transform -> scaler)
comes from common.preprocess, the same function DNN.py trains with. It used to be
duplicated here by copy-paste; that is exactly how the feature set drifted.
"""

import os
import sys

import numpy as np
import torch
import uproot

import common
from common import SAMPLES_DIR, TREE

USAGE = (f"usage: python3 {os.path.basename(__file__)} "
         f"<{'|'.join(common.TRAININGS)}> [seed] [--samples a,b,c] [--region R] [--year Y]")

# Everything in Samples/. Defined ONCE in common.py and imported here, so DNN and BDT
# necessarily score the same files -- these were two hand-maintained literal lists that
# had already drifted apart (BDT was 13 samples short while its comment claimed they
# were identical). era and jet bin became BRANCHES on 2026-09-04, so the 25/12 per-era
# names collapsed to these 9 files; use common.load(era=, jet_bin=) to slice them.
ALL_SAMPLES = common.ALL_SAMPLES

argv = sys.argv[1:]
SAMPLES = ALL_SAMPLES
# --region R scores the control-region skim Samples/CR/<R>/<name>.root (make_samples_nano.py
# --region) into Prediction/<R>_<name>.root, beside the SR files. A stage-2 key reads the
# stage-1 model's Prediction/<R>_<name>.root instead (stage-1 must have scored that region).
YEAR, YEAR_SUB = "2022", ""   # no --year: 2022 into the flat Prediction/ (unchanged)
if "--year" in argv:
    i = argv.index("--year")
    if i + 1 >= len(argv):
        sys.exit(USAGE)
    YEAR = argv[i + 1]
    YEAR_SUB = f"/{YEAR}"
    argv = argv[:i] + argv[i + 2:]
SAMPLES_YEAR_DIR = f"{os.path.dirname(SAMPLES_DIR)}/{YEAR}"
if not os.path.isdir(SAMPLES_YEAR_DIR):
    sys.exit(f"--year {YEAR}: no {SAMPLES_YEAR_DIR}")
REGION = None
if "--region" in argv:
    i = argv.index("--region")
    if i + 1 >= len(argv):
        sys.exit(USAGE)
    REGION = argv[i + 1]
    argv = argv[:i] + argv[i + 2:]
if "--samples" in argv:
    i = argv.index("--samples")
    if i + 1 >= len(argv):
        sys.exit(USAGE)
    SAMPLES = [s for s in argv[i + 1].split(",") if s]
    unknown = [s for s in SAMPLES if s not in ALL_SAMPLES]
    if unknown:
        sys.exit(f"unknown sample(s): {', '.join(unknown)}\n"
                 f"known: {', '.join(ALL_SAMPLES)}")
    argv = argv[:i] + argv[i + 2:]

if len(argv) not in (1, 2):
    sys.exit(USAGE)
BKG = argv[0]
cfg = common.resolve(BKG)
feats = cfg["features"]
SEED = int(argv[1]) if len(argv) == 2 else common.SEED_DEFAULT

MODEL_DIR = common.out_dir_for(BKG, tool="DNN", seed=SEED)
OUT_DIR = f"{MODEL_DIR}/Prediction{YEAR_SUB}"
os.makedirs(OUT_DIR, exist_ok=True)

# A stage-2 config scores from its stage-1 model's Prediction/ dir (a superset of
# Samples/, carrying score_dsmu) so the output file holds BOTH scores and every
# downstream consumer reads one file. The stage-1 threshold is NOT applied here --
# every row gets a score, the cut goes downstream, matching the philosophy above.
s1 = cfg.get("stage1_cut")
IN_DIR = (f"{common.out_dir_for(s1['key'], s1.get('tool', 'DNN'), s1.get('seed'))}/Prediction{YEAR_SUB}"
          if s1 else SAMPLES_YEAR_DIR)
IN_PREFIX = ""
if REGION is not None:
    if s1:
        IN_PREFIX = f"{REGION}_"
    else:
        IN_DIR = f"{SAMPLES_YEAR_DIR}/CR/{REGION}"
OUT_PREFIX = f"{REGION}_" if REGION else ""
SCORE_BRANCH = cfg["score_branch"]

print(f"Loading model from {MODEL_DIR} (background={BKG}, seed={SEED})...")
if SAMPLES is not ALL_SAMPLES:
    print(f"  scoring subset only: {', '.join(SAMPLES)}")
print(f"  inputs from {IN_DIR}, writing {SCORE_BRANCH}")
# Refuses to proceed if this dir's feature stamp, scaler size or input layer
# disagrees with common.py -- the alternative is silently wrong scores.
state = common.check_model_dir(MODEL_DIR, feats)

model = common.phipimuNet(len(feats.names))
model.load_state_dict(state)
model.eval()

scaler_mean = np.load(f"{MODEL_DIR}/scaler_mean.npy")
scaler_scale = np.load(f"{MODEL_DIR}/scaler_scale.npy")

for name in SAMPLES:
    path = f"{IN_DIR}/{IN_PREFIX}{name}.root"
    if not os.path.exists(path):
        if s1:
            sys.exit(f"  {name}: {path} missing -- stage-1 must score {name} first "
                     f"(predict.py {s1['key']} --samples ...,{name}"
                     f"{' --region ' + REGION if REGION else ''}{' --year ' + YEAR if YEAR_SUB else ''})")
        print(f"  {name:24s} MISSING -- skipped")
        continue

    with uproot.open(path)[TREE] as t:
        data = t.arrays(library="np")

    # common.build_matrix, not a local column_stack: feats.names may contain DERIVED
    # features (dphi_met_*) that are computed, not read, and the formula must be the
    # one training used. See common.build_matrix.
    X = common.build_matrix(data, feats)
    n = len(X)

    X, mask = common.preprocess(X, feats)
    # MUST match what DNN.py did at training time. If the model was trained with these
    # inputs blanked and scoring fed it the real values instead, the network would be
    # evaluated off the manifold it was fitted on and the scores would be quietly wrong.
    common.neutralize(X, cfg.get("neutralize", ()), feats)
    scores = np.full(n, -777.0, dtype=np.float32)

    Xp = (X[mask] - scaler_mean) / scaler_scale
    with torch.no_grad():
        s = torch.sigmoid(model(torch.tensor(Xp, dtype=torch.float32))).numpy().flatten()
    scores[mask] = s.astype(np.float32)

    data[SCORE_BRANCH] = scores
    out_file = f"{OUT_DIR}/{OUT_PREFIX}{name}.root"
    with uproot.recreate(out_file) as f:
        f.mktree(TREE, {k: v.dtype for k, v in data.items()})
        f[TREE].extend(data)

    print(f"  {name:24s} {n:>9,} events, {int((~mask).sum()):>5} non-finite -> {out_file}")

print("Done.")
