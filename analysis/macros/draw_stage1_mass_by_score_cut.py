"""Ds_mass and phi_mass, OS data vs W+jets, scanned across STAGE-1-ONLY DNN score cuts.

Stage-1 (ssdata) only -- no stage-2 resonant classifier is applied here, unlike
draw_wp_mass.py. Columns are the score_dsmu working point: no cut, then
eps_sig = 90/70/50% (the project-standard scan points, same as
draw_gentag_mass_modes.py / fom_scan_stage1.py). Thresholds come from
common.stage1_threshold(), the single recipe already used to define stage-2's
training population -- reusing it (rather than hand-rolling the quantile) guarantees
this script's 90% column is the same 90% everywhere else in the project.

W+jets is split into the four GenTag truth groups (cand_gen_mode) and STACKED, same
grouping/colours/order as draw_wp_mass.py / draw_gentag_mass_modes.py:
    mode 1+2   true Ds
    mode 3+4   genuine D->KKpi
    mode 5     D->Kpipi misID reflection
    mode 0,6-10  everything else
Two separate output figures (one per mass variable), each a WP1..4-column
main+ratio grid, following draw_wp_mass.py's per-column layout.

Reads from ssdata's OWN Prediction/ dir (Prediction/{Signal,WtoLNu2Jets,Data_OS}_merged
.root) -- predict.py copies every input branch through, so cand_gen_mode, Ds_mass,
phi_mass and weight all live in the same file as score_dsmu; no join needed.

SIX THINGS THIS SCRIPT GETS RIGHT THAT A NAIVE COPY OF ITS TEMPLATES WOULD MISS
(recorded here because two of the templates this was built from -- draw_wp_mass.py
and the uncommitted draw_ds_mass_signal_data_wjets.py -- do NOT all get them right):

1. Base selection includes score_dsmu > -1 (the non-finite-feature sentinel) even in
   the "no cut" column. draw_ds_mass_signal_data_wjets.py's ossel() omits this (it
   reads SAMPLES_DIR, which has no score branch) -- copying it verbatim here would
   make "no cut" and "eps_sig=90%" disagree on which EVENT SET they start from, not
   just on the score threshold (feedback_compare_like_for_like).

2. OS data has its Ds-mass-SR events (|Ds_mass-M_Ds|<40 MeV) excluded ONCE, up front,
   from the event set used for BOTH panels (draw_wp_mass.py's pattern) -- not via a
   per-panel "blind_bins on the x-axis" trick, which only works when the blind
   variable and the plotted variable are the same. On the phi_mass panel the SR cut
   is event-level, not phi-bin-level, so it removes a roughly flat few-percent slice
   of every phi bin, not a contiguous mass window.

3. W+jets is NEVER SR-excluded for the drawn STACK (it is MC, not blinded) -- but for
   the phi_mass RATIO panel specifically, the denominator uses a second, SR-excluded
   W+jets total so the ratio compares like-for-like event sets (same reasoning as
   #2: data's phi spectrum there is missing a flat SR-shaped slice, so the ratio
   needs the same slice missing from W+jets, or every bin reads systematically low
   by the SR event fraction and the panel is not a closure test). The Ds_mass panel
   needs no such fix: its ratio is only ever read at non-blind bins.

4. weight carries the amcatnloFXFX sign (project_genweight_missing memory). A sparse
   group x cut combination (mode 5 or mode 3+4 at eps_sig=50%) can sum negative in a
   bin; per-group negative-bin counts are printed and a zero line is drawn
   (draw_gentag_mass_modes.py convention) rather than clipping, which would silently
   break "stack sums to the total".

5. The four GenTag groups are asserted to partition the selected W+jets rows --
   catches a cand_gen_mode value outside {0..10} silently vanishing from the stack.

6. Both mass windows are asserted to cover 100% of the selected rows (no silent
   under/overflow drop), for OS data and W+jets, before any cut column is applied.

    source /afs/cern.ch/work/k/kakang/miniconda3/etc/profile.d/conda.sh
    conda activate ds_dnn
    python3 draw_stage1_mass_by_score_cut.py [--add TT,DY] [--key=ssdata_f45]

--key=K picks the stage-1 model (default ssdata_f45): its Prediction/ dir, its thresholds and its
figures dir. If K's training config sets phi_win, the same |phi_mass - M_phi| window is
applied to every sample here (ossel), so the plotted population is the one K was trained on.

--add stacks extra background MC samples (each ONE entry, its own sigma*L weight) UNDER
the W+jets GenTag groups, so the W+jets peak groups sit on top (user 2026-10-22): TT = TT_merged (TTto2L2Nu + TTtoLNu2Q), DY = DY_merged
(DYto2L2Jets 0J/1J/2J). The ratio denominator becomes the full MC sum, and a window table
(low <1.830 / D+- 1.83-1.91 / high >2.008) prints each sample's share and data/MC with
W+jets alone and with everything. Output names get a _wjets_<tt_dy...> suffix so the
W+jets-only figures survive. (--tt is kept as an alias for --add TT.)

--mc-sr-excl also removes the Ds-mass SR (|Ds_mass-M_Ds|<40 MeV) from every MC sample at
the base selection, so the drawn stack (not only the phi_mass ratio denominator, point 3)
covers the same event set as the OS data points. Output names get a _mcsrexcl suffix.

--br-rw multiplies every MC weight (W+jets and --add samples) by common.br_reweight(),
the Pythia->PDG BR factor of GenTag modes 1-4. Output names get a _brrw suffix.

--dy-sf multiplies the DY weights (--add DY) by common.dy_jetbin_sf(), the per-jet-bin DY
normalisation from the Z->mumu CR. Output names get a _dysf suffix.

--years=2022,2023 (2026-12-03): the usual MC-vs-data figure, every sample (data and MC) read from
Prediction/<year>/ of each listed year and concatenated (predict.py --year <year>; MC weights carry
each year's own sigma*L, the DY SF is per era); luminosity = the years' sum; names get
_years_<y1>_<y2>. With --key2 the BDT's Prediction/<year>/ is read (predict.py <key2> --year);
the stage-2 WP thresholds still come from the flat (2022) Prediction/Signal_merged.root.

--stack-years=2022,2023,2024 (2026-12-03): DATA ONLY, no MC (2024 has none). Each column one stage-1
cut (thresholds from the 2022 signal MC, the model is the 2022-trained one); one marker series per
year, read from Prediction/<year>/ (predict.py --year <year>: every year scored on its current
skim). Main panel: the years STACKED in absolute events (user 2026-12-03: "3年叠一起，cut之后还能剩
多少"), total as markers; ratio panel: each year / the first year per fb^-1 (eras.ERAS luminosities). OS data: Ds-mass SR excluded (blind band); --ss: SS data, odd events. Not with
--add/--mc-sr-excl/--br-rw/--dy-sf/--years. Figure name stage1_mass_<var>_by_cut_stackyears_<y1>_...
(stage2_mass_<var>_by_cut_s1eff90_stackyears_... with --key2).

Binning widens as the cut tightens (DS_NSIDE / PHI_WIDTH): Ds_mass 10/20/26/52 MeV,
phi_mass 2/4/5/8 MeV with edges on the phi window (2/3/5/6 MeV without one).
"""
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import mplhep as hep
import uproot

plt.style.use(hep.style.CMS)
sys.path.insert(0, "/afs/cern.ch/work/k/kakang/H2DW/CMSSW_15_0_5/src/analysis/DNN")
import common

EXTRA_DEF = {   # key -> (Prediction file, legend label, colour)
    "TT": ("TT_merged", r"$t\bar{t}$ (2L2Nu + LNu2Q)", "#7f5fbf"),
    "DY": ("DY_merged", r"DY$\to\ell\ell$ (0J+1J+2J)", "#4a90c2"),
}
ADD = []
if "--tt" in sys.argv:
    ADD = ["TT"]
for i, a in enumerate(sys.argv):
    if a.startswith("--add"):
        val = a.split("=", 1)[1] if "=" in a else sys.argv[i + 1]
        ADD = [x for x in val.split(",") if x]
bad = [k for k in ADD if k not in EXTRA_DEF]
if bad:
    sys.exit(f"--add: unknown {bad}; choices {list(EXTRA_DEF)}")
MC_SR_EXCL = "--mc-sr-excl" in sys.argv
BR_RW = "--br-rw" in sys.argv
DY_SF = "--dy-sf" in sys.argv
# --ss (2026-10-21): same-sign files (Data/WtoLNu2Jets/TT/DY _SS_merged), not blinded, and ODD
# events only in every sample -- the ssdata models trained on the even half of SS data.
SS = "--ss" in sys.argv
# --mt=lo,hi (2026-10-21): extra m_T window [lo, hi) on every sample (W_tmass_corr: corrected
# muon + nano MET since the no-JME friends); figure names get _mt<lo>to<hi>.
_mt = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--mt=")), None)
MT = tuple(float(x) for x in _mt.split(",")) if _mt else None
# --met=lo,hi: extra window [lo, hi) on met_pt (nano MET), names get _met<lo>to<hi>.
_met = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--met=")), None)
MET = tuple(float(x) for x in _met.split(",")) if _met else None


def _win_tag(name, w):   # file-name piece, open upper edge written as Inf
    return f"_{name}{w[0]:g}to" + ("Inf" if w[1] >= 1e8 else f"{w[1]:g}")


def _win_txt(lab, w):   # title piece
    return f" -- {lab} >= {w[0]:g} GeV" if w[1] >= 1e8 else f" -- {w[0]:g} <= {lab} < {w[1]:g} GeV"
_years = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--years=")), None)
YEARS = [y for y in _years.split(",") if y] if _years else []
_stack = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--stack-years=")), None)
STACK_YEARS = [y for y in _stack.split(",") if y] if _stack else []
if STACK_YEARS and (ADD or MC_SR_EXCL or BR_RW or DY_SF or YEARS):
    sys.exit("--stack-years is data only: not with --add/--tt/--mc-sr-excl/--br-rw/--dy-sf/--years")
if SS and MC_SR_EXCL:
    sys.exit("--mc-sr-excl matches the blinded OS data; SS data is not blinded")
BR_COLS = ["cand_gen_mode", "cand_gen_common_hf_pdgId"] if BR_RW else []
if DY_SF and "DY" not in ADD:
    sys.exit("--dy-sf needs --add DY")
MODEL_KEY = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--key=")), "ssdata_f45")
PHI_WIN = common.resolve(MODEL_KEY).get("phi_win")
PRED = f"{common.out_dir_for(MODEL_KEY)}/Prediction"
# --key2=<stage-2 BDT key> (2026-10-22): columns become stage-1 eps90 alone, then + stage-2 WP2
# 90/70/50% (score_dsmu_res > thr2; thr2 UNCONDITIONAL on all truth-matched signal, as in
# draw_wp_mass.py; eps_tot of both cuts in each title). Read from that BDT's Prediction/, which
# carries both scores; base selection also requires score_dsmu_res > -1.
KEY2 = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--key2=")), None)
S1_EFF = 0.90
if KEY2 is not None:
    PRED = f"{common.out_dir_for(KEY2, tool='BDT')}/Prediction"
M_DS, M_PHI, SR_HALF = 1.96835, 1.019460, 0.040
LUMI = (sum(e["lumi_pb"] for e in common.ERAS.values() if e["tag"][:4] in YEARS) if YEARS
        else common.ERAS[1]["lumi_pb"] + common.ERAS[2]["lumi_pb"])
SEL = [*common.SELECTION]  # corrected muon cuts + charge branches + n_bjet_corr

CUTS = [
    (None, "no cut"),
    (0.90, r"$\varepsilon_{sig}$=90%"),
    (0.70, r"$\varepsilon_{sig}$=70%"),
    (0.50, r"$\varepsilon_{sig}$=50%"),
]

GROUPS = [   # stack bottom -> top, same order/colours as draw_wp_mass.py
    (r"other (mode 0,6-10)",         [0, 6, 7, 8, 9, 10], "#5a9e78"),
    (r"D$\to$K$\pi\pi$ misID (5)",   [5],                 "#e6c229"),
    (r"genuine D$\to$KK$\pi$ (3+4)", [3, 4],              "#e07a3c"),
    (r"true D$_s$ (mode 1+2)",       [1, 2],              "#c0392b"),
]

# Bin width grows as the cut tightens (fewer events). Ds_mass: sideband bins per side of
# the blind window (each side 0.26 GeV) -> 10/20/26/52 MeV, same as draw_os_minus_ss.py;
# the SR is split into bins of the same width when it divides 80 MeV (10, 20), else it is
# ONE bin whose content is drawn scaled to the sideband width. phi_mass: uniform widths.
DS_NSIDE = {None: 26, 0.90: 13, 0.70: 10, 0.50: 5}
# With a phi window the edges sit on M_phi +- PHI_WIN (widths divide 40 MeV) plus two empty
# bins either side, so no bin is cut by the window; without one, 0.984-1.074 (divide 90 MeV).
PHI_WIDTH = ({None: 0.002, 0.90: 0.004, 0.70: 0.005, 0.50: 0.008} if PHI_WIN is not None
             else {None: 0.002, 0.90: 0.003, 0.70: 0.005, 0.50: 0.006})


def ds_edges(eff):
    n = DS_NSIDE[eff]
    w = (0.3 - SR_HALF) / n
    n_sr = int(round(2 * SR_HALF / w))
    n_sr = n_sr if abs(n_sr * w - 2 * SR_HALF) < 1e-9 else 1
    return np.concatenate([np.linspace(M_DS - 0.3, M_DS - SR_HALF, n + 1),
                           np.linspace(M_DS - SR_HALF, M_DS + SR_HALF, n_sr + 1)[1:-1],
                           np.linspace(M_DS + SR_HALF, M_DS + 0.3, n + 1)])


def phi_edges(eff):
    w = PHI_WIDTH[eff]
    lo, hi = ((M_PHI - PHI_WIN - 2 * w, M_PHI + PHI_WIN + 2 * w) if PHI_WIN is not None
              else (0.984, 1.074))
    n = int(round((hi - lo) / w))
    assert abs(n * w - (hi - lo)) < 1e-9, (lo, hi, w)
    return np.linspace(lo, hi, n + 1)


def phi_clip(x):
    """The window cut is evaluated in float32, so a few passing rows sit a float32 hair
    outside M_phi +- PHI_WIN and would land in the empty bins next to the window; clip them
    onto it (only rows that already passed the cut, never more than ~1e-7 GeV)."""
    if PHI_WIN is None:
        return x
    return np.clip(x, M_PHI - PHI_WIN + 1e-7, M_PHI + PHI_WIN - 1e-7)


VARS = [   # (branch, xlabel, edges(eff), blind half-width or None, ref line or None)
    ("Ds_mass", r"$M(K^+K^-\pi^\pm)$ [GeV]", ds_edges, None if SS else SR_HALF, None),
    ("phi_mass", r"$M(K^+K^-)$ [GeV]", phi_edges, None, M_PHI),
]


def ossel(a):
    # common.selection_mask, NOT a hand-written copy. The analysis selection changed on
    # 2026-09-21: the old `num_os_mu_tight == 1 & num_ss_mu_tight == 0` was not a muon
    # selection at all (the producer counts every tight muon with no pt/eta/iso cut, so
    # it acted as an uncalibrated soft-in-jet-muon tag rejecting 7.6% of OS data against
    # 2.0% of signal) and was replaced by the corrected-quantity cuts already baked into
    # NanoMVA/Samples/. Keeping the old copy here would draw this figure on a DIFFERENT
    # event set than the model on the x-axis was trained and scored with -- exactly the
    # like-for-like failure point 1 of this docstring warns about, one level up.
    m = common.selection_mask(a) & (a["score_dsmu"] > -1)
    if KEY2 is not None:
        m &= a["score_dsmu_res"] > -1
    if PHI_WIN is not None:
        m &= np.abs(a["phi_mass"] - M_PHI) < PHI_WIN
    if SS:
        m &= (a["event"] % 2) == 1
    if MT:
        m &= (a["W_tmass_corr"] >= MT[0]) & (a["W_tmass_corr"] < MT[1])
    if MET:
        m &= (a["met_pt"] >= MET[0]) & (a["met_pt"] < MET[1])
    return m


def rd(name, extra, flat=False):
    """flat=True: always the flat Prediction/<name>.root (the 2022 signal that defines the WPs)."""
    cols = (["Ds_mass", "phi_mass", "score_dsmu", "event", "W_tmass_corr", "met_pt"] + SEL + extra
            + (["score_dsmu_res"] if KEY2 is not None else []))
    if not YEARS or flat:
        return uproot.open(f"{PRED}/{name}.root")["Events"].arrays(cols, library="np")
    parts = []
    for y in YEARS:   # --years: the same file of every year, concatenated
        path = f"{PRED}/{y}/{name}.root"
        if not os.path.exists(path):
            sys.exit(f"missing {path} (predict.py {MODEL_KEY} --year {y} --samples {name})")
        parts.append(uproot.open(path)["Events"].arrays(cols, library="np"))
    return {k: np.concatenate([p[k] for p in parts]) for k in parts[0]}


# ---- stage-1 thresholds: same recipe as stage-2's training population ----
THR = {}
if KEY2 is None:
    for eff, _lbl in CUTS:
        if eff is None:
            continue
        thr, _n = common.stage1_threshold(dict(key=MODEL_KEY, tool="DNN", seed=42, eff_sig=eff))
        THR[eff] = thr
else:
    THR1, _n = common.stage1_threshold(dict(key=MODEL_KEY, tool="DNN", seed=42, eff_sig=S1_EFF))
    _g = rd("Signal_merged", ["Ds_match", "mu_match", "weight"], flat=True)
    _gm = ossel(_g) & _g["Ds_match"].astype(bool) & _g["mu_match"].astype(bool)
    _s1, _s2, _sw = _g["score_dsmu"][_gm], _g["score_dsmu_res"][_gm], _g["weight"][_gm]
    THR2 = {e: float(np.quantile(_s2, 1 - e)) for e in (0.90, 0.70, 0.50)}
    _cuts = [(None, rf"stage-1 $\varepsilon$={S1_EFF:.0%} only")]
    for e, t2 in THR2.items():
        eps = _sw[(_s1 > THR1) & (_s2 > t2)].sum() / _sw.sum()
        print(f"stage-2 {KEY2}: WP2 {e} -> score_dsmu_res > {t2:.6f}, eps_tot {eps:.4f}")
        _cuts.append((e, rf"+ {KEY2} WP2 {e:.0%} ($\varepsilon_{{tot}}$={eps:.1%})"))
    _eps1 = _sw[_s1 > THR1].sum() / _sw.sum()
    _cuts[0] = (None, rf"stage-1 $\varepsilon$={S1_EFF:.0%} only ($\varepsilon_{{tot}}$={_eps1:.1%})")
    CUTS = _cuts


def colmask(s1, s2, eff):
    """Rows passing column `eff`'s cut (stage-1 scan, or stage-1 eps90 + stage-2 WP2 with --key2)."""
    if KEY2 is None:
        return np.ones(len(s1), dtype=bool) if eff is None else (s1 > THR[eff])
    m = s1 > THR1
    return m if eff is None else (m & (s2 > THR2[eff]))


def bin_key(eff):   # binning per column: with --key2 the stage-1-only column uses the eps90 bins
    return eff if KEY2 is None else (S1_EFF if eff is None else eff)

YEAR_STYLE = {"2022": ("black", "s"), "2023": ("#c0392b", "o"), "2024": ("#4a90c2", "^"),
              "2025": ("#5a9e78", "v")}


def draw_years():
    """--years: per-fb data spectra of several years, one column per stage-1 cut (data only)."""
    D = {}
    for y in STACK_YEARS:
        lumi = sum(e["lumi_pb"] for e in common.ERAS.values() if e["tag"][:4] == y) / 1000.0
        if lumi <= 0:
            sys.exit(f"--years: no luminosity for {y} in eras.ERAS")
        path = f"{PRED}/{y}/{'Data_SS_merged' if SS else 'Data_OS_merged'}.root"
        if not os.path.exists(path):
            sys.exit(f"missing {path} (predict.py {MODEL_KEY} --year {y})")
        with uproot.open(path)["Events"] as t:
            d = t.arrays(["Ds_mass", "phi_mass", "score_dsmu", "event", "W_tmass_corr", "met_pt"] + SEL
                         + (["score_dsmu_res"] if KEY2 is not None else []), library="np")
        common.check_charge_config(d, SS, f"data {y}")
        dk = ossel(d) & (SS | (np.abs(d["Ds_mass"] - M_DS) >= SR_HALF))
        D[y] = dict(Ds_mass=d["Ds_mass"][dk], phi_mass=phi_clip(d["phi_mass"][dk]),
                    score=d["score_dsmu"][dk], lumi=lumi,
                    score2=d["score_dsmu_res"][dk] if KEY2 is not None else None)
        print(f"{y} {'SS' if SS else 'OS'} data: {len(d['Ds_mass']):,} rows -> {dk.sum():,} after selection"
              + ("+odd events" if SS else "+Ds-SR-excluded") + f", {lumi:.2f} fb^-1")
    ref = STACK_YEARS[0]
    for branch, xlabel, edges_fn, blind_half, refline in VARS:
        ncols = len(CUTS)
        fig = plt.figure(figsize=(7.2 * ncols, 7.5))
        outer = gridspec.GridSpec(1, ncols, figure=fig, wspace=0.30)
        for col, (eff, lbl) in enumerate(CUTS):
            bins = edges_fn(bin_key(eff))
            bc = 0.5 * (bins[1:] + bins[:-1])
            widths = np.diff(bins)
            width = widths[0]
            scale = width / widths
            vis = ~((np.abs(bc - M_DS) < blind_half) if blind_half else np.zeros_like(bc, dtype=bool))
            inner = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=outer[col],
                                                     height_ratios=[3, 1], hspace=0.05)
            ax, rax = fig.add_subplot(inner[0]), fig.add_subplot(inner[1])
            H, bottom = {}, np.zeros(len(bc))
            for y in STACK_YEARS:
                X = D[y]
                m = colmask(X["score"], X["score2"], eff)
                h, _ = np.histogram(X[branch][m], bins=bins)
                assert m.sum() - h.sum() <= 5, f"{y} {branch} {lbl}: {m.sum() - h.sum()} rows dropped as overflow"
                H[y] = h
                hv = np.where(vis, h, 0)
                cl, mk = YEAR_STYLE.get(y, ("grey", "x"))
                ax.bar(bc, hv * scale, width=widths, bottom=bottom, color=cl, alpha=0.55, edgecolor="none",
                       label=f"{y}  {X['lumi']:.1f} fb$^{{-1}}$  N={h.sum():,}"
                             f"  ({h.sum() / X['lumi']:,.0f} / fb$^{{-1}}$)")
                bottom = bottom + hv * scale
                if y != ref:
                    with np.errstate(invalid="ignore", divide="ignore"):
                        hr = H[ref] / D[ref]["lumi"]
                        r = np.where(vis & (H[ref] > 0) & (h > 0), (h / X["lumi"]) / hr, np.nan)
                        re = r * np.sqrt(1.0 / np.maximum(h, 1) + 1.0 / np.maximum(H[ref], 1))
                    rax.errorbar(bc, r, yerr=re, fmt=mk, ms=3.5, color=cl, elinewidth=1.0)
            tot = sum(H.values())
            tv = np.where(vis, tot, 0)
            lumi_all = sum(D[y]["lumi"] for y in STACK_YEARS)
            ax.errorbar(bc, np.where(vis, tot * scale, np.nan), yerr=np.sqrt(tv) * scale, fmt="o", ms=4,
                        color="black", elinewidth=1.2,
                        label=f"sum {lumi_all:.1f} fb$^{{-1}}$  N={tot.sum():,}")
            peak = float(np.nanmax(np.where(vis, (tot + np.sqrt(tv)) * scale, np.nan)))
            if blind_half:
                ax.axvspan(M_DS - blind_half, M_DS + blind_half, color="grey", alpha=0.15, zorder=0)
                rax.axvspan(M_DS - blind_half, M_DS + blind_half, color="grey", alpha=0.15)
            if refline:
                ax.axvline(refline, color="green", ls=":", lw=1.4)
            ax.set_xlim(bins[0], bins[-1])
            ax.set_ylim(0, peak * 1.5 if peak > 0 else 1.0)
            ax.tick_params(labelbottom=False)
            ax.set_ylabel(f"Events / {width * 1000:.0f} MeV", fontsize=14 if col else None)
            ax.legend(fontsize=8, loc="upper right")
            ax.set_title(lbl, fontsize=13, pad=6)
            if col == 0:
                hep.cms.label(ax=ax, data=True, text="Preliminary", rlabel="(13.6 TeV)", fontsize=10)
            rax.axhline(1.0, color="black", lw=1.0)
            rax.set_ylim(0.0, 1.99)
            rax.set_yticks([0.5, 1.0, 1.5])
            rax.set_xlim(bins[0], bins[-1])
            rax.set_xlabel(xlabel)
            if col == 0:
                rax.set_ylabel(f"year / {ref} (per fb$^{{-1}}$)", fontsize=12)
            print(f"{branch} col={lbl!r}: " + "  ".join(
                f"{y} N={H[y].sum():,} ({H[y].sum() / D[y]['lumi']:,.1f}/fb)" for y in STACK_YEARS)
                + f"  sum N={tot.sum():,}")
        var_tex = r"$M(K^+K^-\pi^\pm)$" if branch == "Ds_mass" else r"$M(K^+K^-)$"
        fig.suptitle((f"Stage-1 ({MODEL_KEY} DNN, trained on 2022) score cut scan -- {var_tex} -- " if KEY2 is None
                      else f"Stage-1 ({MODEL_KEY} DNN) eps{round(100 * S1_EFF)} + stage-2 ({KEY2} BDT) WP2 scan"
                           f" (both trained on 2022) -- {var_tex} -- ")
                     + ("SS data, odd events" if SS else "OS data, Ds-SR excluded") + " -- years stacked"
                     + (_win_txt("m$_T$", MT) if MT else "") + (_win_txt(r"$p_T^{miss}$", MET) if MET else ""),
                     fontsize=15)
        out = common.fig_path("closure", (f"stage1_mass_{branch}_by_cut" if KEY2 is None
                                          else f"stage2_mass_{branch}_by_cut_s1eff{round(100 * S1_EFF)}")
                              + f"_stackyears_{'_'.join(STACK_YEARS)}"
                              + ("_ss" if SS else "")
                              + (_win_tag("mt", MT) if MT else "") + (_win_tag("met", MET) if MET else "")
                              + ".png", **(dict(key=MODEL_KEY) if KEY2 is None else dict(key=KEY2, tool="BDT")))
        plt.savefig(out, dpi=120, bbox_inches="tight")
        plt.close(fig)
        print(f"Saved {out}")


if STACK_YEARS:
    draw_years()
    sys.exit(0)

# ---- W+jets GenTag: base selection (OS + b-veto + score>-1), full mass range ----
w = rd("WtoLNu2Jets_SS_merged" if SS else "WtoLNu2Jets_merged", list(dict.fromkeys(["cand_gen_mode", "weight"] + BR_COLS)))
if BR_RW:
    w["weight"] = w["weight"] * common.br_reweight(w)
wk = ossel(w)
if MC_SR_EXCL:
    wk &= np.abs(w["Ds_mass"] - M_DS) >= SR_HALF
print(f"W+jets: {len(w['Ds_mass']):,} rows -> {wk.sum():,} after b-veto+score>-1" + ("+odd events" if SS else "")
      + ("+Ds-SR-excluded" if MC_SR_EXCL else ""))
w_ds, w_phi = w["Ds_mass"][wk], phi_clip(w["phi_mass"][wk])
w_mode, w_score, w_w = w["cand_gen_mode"][wk], w["score_dsmu"][wk], w["weight"][wk].astype(float)
w_score2 = w["score_dsmu_res"][wk] if KEY2 is not None else None
w_not_sr = np.abs(w_ds - M_DS) >= SR_HALF

for branch, vals in (("Ds_mass", w_ds), ("phi_mass", w_phi)):
    bins = next(f for br, _l, f, _bh, _r in VARS if br == branch)(None)
    n_out = len(vals) - ((vals >= bins[0]) & (vals <= bins[-1])).sum()
    # A handful of rows can sit float-precision-past the post-fit |M-M_Ds|<0.3 cut
    # boundary the tuplizer applied; anything beyond that (a bin-range typo) is loud.
    assert n_out <= max(5, int(1e-5 * len(vals))), (
        f"W+jets {branch}: {n_out} selected rows fall outside "
        f"[{bins[0]:.4f},{bins[-1]:.4f}] -- would be silently dropped as overflow.")
    if n_out:
        print(f"  W+jets {branch}: {n_out} row(s) just outside the bin range "
              f"(float-precision edge of the post-fit mass cut) -- dropped from the hist")

grp_masks = [np.isin(w_mode, ms) for _l, ms, _c in GROUPS]
covered = np.logical_or.reduce(grp_masks)
assert covered.all(), (
    f"{(~covered).sum()} W+jets rows have cand_gen_mode outside the four groups "
    f"({sorted(np.unique(w_mode[~covered]).tolist())}) -- would silently vanish "
    f"from the stack.")

# ---- extra background MC (--add): same base selection, full mass range, never SR-excluded ----
EXTRA = {}
for key in ADD:
    fname, _lab, _col = EXTRA_DEF[key]
    if SS:
        fname = fname.replace("_merged", "_SS_merged")
    x = rd(fname, ["weight"] + BR_COLS + (["jet_bin", "era"] if DY_SF and key == "DY" else []))
    if BR_RW:
        x["weight"] = x["weight"] * common.br_reweight(x)
    if DY_SF and key == "DY":
        x["weight"] = x["weight"] * common.dy_jetbin_sf(x)
    xk = ossel(x)
    if MC_SR_EXCL:
        xk &= np.abs(x["Ds_mass"] - M_DS) >= SR_HALF
    print(f"{key}: {len(x['Ds_mass']):,} rows -> {xk.sum():,} after b-veto+score>-1" + ("+odd events" if SS else ""))
    EXTRA[key] = dict(Ds_mass=x["Ds_mass"][xk], phi_mass=phi_clip(x["phi_mass"][xk]),
                      score=x["score_dsmu"][xk], w=x["weight"][xk].astype(float),
                      score2=x["score_dsmu_res"][xk] if KEY2 is not None else None)
    EXTRA[key]["not_sr"] = np.abs(EXTRA[key]["Ds_mass"] - M_DS) >= SR_HALF

# ---- OS data: base selection, Ds-mass SR excluded ONCE for both panels (point 2) ----
d = rd("Data_SS_merged" if SS else "Data_OS_merged", [])
dk = ossel(d) & (SS | (np.abs(d["Ds_mass"] - M_DS) >= SR_HALF))
common.check_charge_config(d, SS, "data")   # exits if the file is not the charge asked for
print(f"{'SS' if SS else 'OS'} data: {len(d['Ds_mass']):,} rows -> {dk.sum():,} after b-veto+score>-1"
      + ("+odd events" if SS else "+Ds-SR-excluded"))
d_ds, d_phi, d_score = d["Ds_mass"][dk], phi_clip(d["phi_mass"][dk]), d["score_dsmu"][dk]
d_score2 = d["score_dsmu_res"][dk] if KEY2 is not None else None

for branch, vals in (("Ds_mass", d_ds), ("phi_mass", d_phi)):
    bins = next(f for br, _l, f, _bh, _r in VARS if br == branch)(None)
    n_out = len(vals) - ((vals >= bins[0]) & (vals <= bins[-1])).sum()
    assert n_out <= max(5, int(1e-5 * len(vals))), (
        f"OS data {branch}: {n_out} selected rows fall outside "
        f"[{bins[0]:.4f},{bins[-1]:.4f}] -- would be silently dropped as overflow.")
    if n_out:
        print(f"  OS data {branch}: {n_out} row(s) just outside the bin range "
              f"(float-precision edge of the post-fit mass cut) -- dropped from the hist")


def hist(vals, w=None, bins=None):
    h, _ = np.histogram(vals, bins=bins, weights=w)
    e2, _ = np.histogram(vals, bins=bins, weights=(w ** 2) if w is not None else None)
    return h, np.sqrt(e2)


for branch, xlabel, edges_fn, blind_half, refline in VARS:
    w_vals = w_ds if branch == "Ds_mass" else w_phi
    d_vals = d_ds if branch == "Ds_mass" else d_phi

    ncols = len(CUTS)
    fig = plt.figure(figsize=(7.2 * ncols, 7.5))
    outer = gridspec.GridSpec(1, ncols, figure=fig, wspace=0.30)

    for col, (eff, lbl) in enumerate(CUTS):
        cutmask = colmask(w_score, w_score2, eff)
        dcutmask = colmask(d_score, d_score2, eff)

        bins = edges_fn(bin_key(eff))
        bc = 0.5 * (bins[1:] + bins[:-1])
        widths = np.diff(bins)
        width = widths[0]               # sideband bin width: the "Events / X MeV" unit
        scale = width / widths          # != 1 only for a single wide SR bin (drawn only)
        blind_bins = ((np.abs(bc - M_DS) < blind_half) if blind_half
                      else np.zeros_like(bc, dtype=bool))
        vis = ~blind_bins

        inner = gridspec.GridSpecFromSubplotSpec(
            2, 1, subplot_spec=outer[col], height_ratios=[3, 1], hspace=0.05)
        ax, rax = fig.add_subplot(inner[0]), fig.add_subplot(inner[1])

        # ---- stacked W+jets, full range (never SR-excluded -- point 3) ----
        hs, errs = [], []
        for (lab, _ms, _c), gm in zip(GROUPS, grp_masks):
            m = gm & cutmask
            h, e = hist(w_vals[m], w_w[m], bins)
            neg = (h < 0).sum()
            if neg:
                print(f"  [{branch} col={lbl!r} group={lab!r}] {neg} bin(s) sum negative "
                      f"(amcatnloFXFX sign, point 4) -- min={h.min():.3g}")
            hs.append(h); errs.append(e)
        tot_wj = np.sum(hs, axis=0)
        h_extra, xcuts = {}, {}
        for key, X in EXTRA.items():
            xcuts[key] = colmask(X["score"], X["score2"], eff)
            h, e = hist(X[branch][xcuts[key]], X["w"][xcuts[key]], bins)
            hs.append(h); errs.append(e); h_extra[key] = h
        tot = np.sum(hs, axis=0)
        tot_err = np.sqrt(np.sum(np.square(errs), axis=0))

        bottom = np.zeros(len(bc))
        stack = GROUPS + [(EXTRA_DEF[k][1], None, EXTRA_DEF[k][2]) for k in EXTRA]
        # draw order bottom -> top: extra MC (DY/TT), then W+jets with its peaks on top
        pairs = list(zip(stack, hs))
        pairs = pairs[len(GROUPS):] + pairs[:len(GROUPS)]
        for (lab, _ms, cl), h in pairs:
            ax.bar(bc, h * scale, width=widths, bottom=bottom, color=cl, alpha=0.9,
                   label=f"{lab}  N={h.sum():,.0f}", edgecolor="none")
            bottom = bottom + h * scale
        ax.bar(bc, 2 * tot_err * scale, width=widths, bottom=(tot - tot_err) * scale, color="none",
               hatch="////", edgecolor="0.35", linewidth=0.0, zorder=3,
               label="MC stat")
        ax.axhline(0, color="black", lw=0.8, alpha=0.5)

        # ---- ratio denominator: SR-excluded W+jets total, phi_mass panel only
        # (point 3) -- Ds_mass panel reuses `tot`, read only at vis bins ----
        if blind_half is None and not SS:   # SS data is not SR-excluded: plain total
            m_ratio = cutmask & w_not_sr
            tot_ratio, _ = hist(w_vals[m_ratio], w_w[m_ratio], bins)
            for key, X in EXTRA.items():
                mt = xcuts[key] & X["not_sr"]
                tot_ratio = tot_ratio + hist(X[branch][mt], X["w"][mt], bins)[0]
        else:
            tot_ratio = tot

        dh, _ = np.histogram(d_vals[dcutmask], bins=bins)
        n_drop = dcutmask.sum() - dh.sum()
        assert n_drop <= 5, (
            f"{branch} col={lbl!r}: histogram dropped "
            f"{n_drop} OS data events as under/overflow.")
        dh_m = (np.where(vis, dh, np.nan) if blind_half else dh.astype(float)) * scale
        ax.errorbar(bc, dh_m, yerr=(np.sqrt(np.where(vis, dh, 0)) if blind_half
                                    else np.sqrt(dh)) * scale,
                    fmt="o", ms=4, color="black", elinewidth=1.2,
                    label=f"{'SS data (odd events)' if SS else 'OS data (Ds-SR excl.)'}  N={dh.sum():,.0f}")

        if blind_half:
            ax.axvspan(M_DS - blind_half, M_DS + blind_half, color="grey", alpha=0.15, zorder=0)
        if refline:
            ax.axvline(refline, color="green", ls=":", lw=1.4)

        ax.set_xlim(bins[0], bins[-1])
        peak = np.nanmax([bottom.max(), np.nanmax(dh_m)])
        ax.set_ylim(0, peak * 1.5 if peak > 0 else 1.0)
        ax.tick_params(labelbottom=False)
        ax.set_ylabel(f"Events / {width*1000:.0f} MeV", fontsize=14 if col else None)
        ax.legend(fontsize=8, loc="upper right")
        ax.set_title(f"{lbl}", fontsize=13, pad=6)
        if col == 0:
            hep.cms.label(ax=ax, data=True, text="Preliminary",
                          rlabel=rf"{LUMI/1000:.1f} fb$^{{-1}}$ (13.6 TeV)", fontsize=10)

        with np.errstate(invalid="ignore", divide="ignore"):
            r = np.where(vis & (tot_ratio > 0), dh / tot_ratio, np.nan)
            re = np.where(vis & (tot_ratio > 0),
                          np.sqrt(np.where(vis, dh, 0)) / tot_ratio, np.nan)
            mc_band = np.where(vis & (tot_ratio > 0), tot_err / tot_ratio, np.nan)
        rax.bar(bc, 2 * mc_band, width=widths, bottom=1 - mc_band, color="none",
                hatch="////", edgecolor="0.35", linewidth=0.0)
        rax.errorbar(bc, r, yerr=re, fmt="o", ms=3.5, color="black", elinewidth=1.0)
        rax.axhline(1.0, color="red", lw=1.0)
        if blind_half:
            rax.axvspan(M_DS - blind_half, M_DS + blind_half, color="grey", alpha=0.15)
        rax.set_ylim(0.0, 1.99)
        rax.set_yticks([0.5, 1.0, 1.5])
        rax.set_xlim(bins[0], bins[-1])
        rax.set_xlabel(xlabel)
        if col == 0:
            rax.set_ylabel("data / MC")

        print(f"{branch} col={lbl!r}: W+jets N={tot_wj.sum():,.1f} (n={cutmask.sum():,})  "
              + "".join(f"{k} N={h.sum():,.1f}  " for k, h in h_extra.items())
              + f"{'SS' if SS else 'OS'} data N={dh.sum():,.0f} (n={dcutmask.sum():,})")
        if branch == "Ds_mass" and EXTRA:
            # Counted on the unbinned Ds_mass, NOT from the histograms: the drawn bin width
            # changes with the cut and its edges do not fall on 1.830 / 1.910 (until
            # 2026-10-19 the table read bin centres, which moved these window edges).
            WIN = (("low <1.830", lambda x: x < 1.830),
                   ("D+- 1.83-1.91", lambda x: (x >= 1.830) & (x < 1.910)),
                   ("high >2.008", lambda x: x > M_DS + SR_HALF))
            for wname, wf in WIN:
                mw = cutmask & wf(w_vals)
                nw, e2 = w_w[mw].sum(), (w_w[mw] ** 2).sum()
                xs = {}
                for key, X in EXTRA.items():
                    mx = xcuts[key] & wf(X[branch])
                    xs[key] = X["w"][mx].sum()
                    e2 += (X["w"][mx] ** 2).sum()
                nall = nw + sum(xs.values())
                ew = np.sqrt(e2)
                nd = int((dcutmask & wf(d_vals)).sum())
                rr = nd / nall
                shares = "  ".join(f"{k} {v:9,.1f} ({100*v/nall:4.1f}%)" for k, v in xs.items())
                print(f"    {wname:14}: data {nd:9,.0f}  W+jets {nw:11,.1f}  {shares}"
                      f"  data/Wjets {nd/nw:.3f}"
                      f"  data/allMC {rr:.3f}+-{rr*np.hypot(1/np.sqrt(max(nd,1)), ew/nall):.3f}")

    var_tex = r"$M(K^+K^-\pi^\pm)$" if branch == "Ds_mass" else r"$M(K^+K^-)$"
    fig.suptitle((f"Stage-1 ({MODEL_KEY} DNN) score cut scan -- {var_tex}" if KEY2 is None else
                  f"Stage-1 ({MODEL_KEY} DNN) eps{round(100 * S1_EFF)} + stage-2 ({KEY2} BDT) WP2 scan -- {var_tex}")
                 + " -- MC: skim weight" + (" x BR rw" if BR_RW else "")
                 + (" x DY jet-bin SF" if DY_SF else "")
                 + ("".join(f" + {k}" for k in EXTRA) and " -- W+jets" + "".join(f" + {k}" for k in EXTRA))
                 + (" -- SS, odd events" if SS else "")
                 + (" -- " + "+".join(YEARS) if YEARS else "")
                 + (_win_txt("m$_T$", MT) if MT else "")
                 + (_win_txt(r"$p_T^{miss}$", MET) if MET else ""),
                 fontsize=15)

    out = common.fig_path("closure", (f"stage1_mass_{branch}_by_cut" if KEY2 is None
                                      else f"stage2_mass_{branch}_by_cut_s1eff{round(100 * S1_EFF)}")
                          + ("_wjets_" + "_".join(k.lower() for k in EXTRA) if EXTRA else "")
                          + ("_mcsrexcl" if MC_SR_EXCL else "")
                          + ("_brrw" if BR_RW else "")
                          + ("_dysf" if DY_SF else "")
                          + ("_ss" if SS else "")
                          + ("_years_" + "_".join(YEARS) if YEARS else "")
                          + (_win_tag("mt", MT) if MT else "") + (_win_tag("met", MET) if MET else "")
                          + ".png", **(dict(key=MODEL_KEY) if KEY2 is None else dict(key=KEY2, tool="BDT")))
    plt.savefig(out, dpi=120, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out}")
