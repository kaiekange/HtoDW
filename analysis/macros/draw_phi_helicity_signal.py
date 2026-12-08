"""phi helicity angle theta'_K, reco level: cos, cos^2 and cos^3 (one figure each).

theta'_K = angle between the K+ momentum in the phi rest frame and the phi momentum
in the Ds rest frame (helicity axis). Ds -> phi pi is P -> V P, so a real phi from a
Ds (or a D+ -> phi pi) is longitudinal: dN/dcos = (3/2) cos^2, so v = cos^3 (signed) is
FLAT for it, dN/dv = 1/2 on [-1, 1]; flat-in-cos (no polarisation) becomes
dN/dv = 1/(6 |v|^(2/3)), peaked at v = 0. In cos^2: (3/2) sqrt(u) vs 1/(2 sqrt(u)).
Every figure is drawn in all three variables (VARS); a["c"] holds cos, a["u"] the plotted one.

Computed lab -> Ds -> phi with the reco K+/K-/pi 3-momenta and PDG masses. "Kp"/"Km"
in the tree are named by charge relative to the muon, so the K+ is picked by
Kp_charge. Cross-check: cos(theta'_K) == -cos(K+, pi) in the phi rest frame (asserted).

Selection everywhere: common.selection_mask & score_dsmu > -1 & |M(KK) - M_phi| < phi_win
of the ssdata_f45 config (20 MeV) -- the stage-1 population.

Default mode: signal only (Prediction/Signal_merged.root, the file the stage-1 WPs are
defined on), DsW / DsstW, Ds_match only, with the ideal f_L = 1 expectation as a step
histogram.

--bkg: OS data and background MC, columns no cut / stage-1 eps_sig = 90%
(common.stage1_threshold, ssdata_f45).
  * top + ratio: ABSOLUTE OS data vs MC stack, both in the Ds-mass SIDEBAND (OS data is
    blinded, so the MC SR is removed too). Stack bottom->top DY, tt, W+jets GenTag groups.
  * bottom: shapes normalised to unit area: truth-matched signal, OS data (sideband),
    and each background component in the Ds-mass SR (|M - M_Ds| < 40 MeV).
Data and background MC are read from Prediction/2022/ (re-scored 2026-12-03); the flat
Prediction/ files are older. MC weight = skim weight x BR rw (GenTag) x DY jet-bin SF.

    source /afs/cern.ch/work/k/kakang/miniconda3/etc/profile.d/conda.sh
    conda activate ds_dnn
    python3 draw_phi_helicity_signal.py [--bkg] [--years=2022,2023]
"""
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

KEY = "ssdata_f45"
PRED = f"{common.out_dir_for(KEY)}/Prediction"
PHI_WIN = common.resolve(KEY).get("phi_win")
M_K, M_PI, M_DS, M_PHI, SR_HALF = 0.493677, 0.13957039, 1.96835, 1.019460, 0.040
# --years=2022,2023: data and background MC from Prediction/<year>/ of each year, concatenated
# (each MC row carries its own year's sigma*L; DY SF per era). Signal and the stage-1 threshold
# stay the flat 2022 Prediction/Signal_merged.root (no 2023 signal).
YEARS = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--years=")), "2022").split(",")
LUMI_FB = sum(e["lumi_pb"] for e in common.ERAS.values() if e["tag"][:4] in YEARS) / 1000.0
YTAG = "_".join(YEARS)
YTXT = "+".join(YEARS)
MOM = [f"{p}_{c}" for p in ("Kp", "Km", "pi") for c in ("px", "py", "pz")]
BASE = MOM + ["Kp_charge", "Km_charge", "Ds_mass", "phi_mass", "score_dsmu", "weight",
              *common.SELECTION]
RATIO_YMAX = 2.0

# name -> (transform of cos, bin edges, x label, CDF of longit. phi, CDF of flat-in-cos, shape ymax)
VARS = {
    "cos":  (lambda c: c, np.linspace(-1, 1, 21), r"$\cos\theta'_K$",
             lambda x: (x**3 + 1) / 2, lambda x: (x + 1) / 2, 1.8),
    "cos2": (lambda c: c**2, np.linspace(0, 1, 21), r"$\cos^2\theta'_K$",
             lambda x: x**1.5, lambda x: np.sqrt(x), 5.5),
    "cos3": (lambda c: c**3, np.linspace(-1, 1, 21), r"$\cos^3\theta'_K$",
             lambda x: (x + 1) / 2, lambda x: (np.cbrt(x) + 1) / 2, 3.5),
}


def set_var(name):
    """Rebind the plotting globals to one variable and return its transform."""
    global VAR, BINS, BC, WIDTH, XLABEL, POL, UNPOL, SHAPE_YMAX
    fn, BINS, XLABEL, cpol, cunp, SHAPE_YMAX = VARS[name]
    VAR = name
    BC = 0.5 * (BINS[1:] + BINS[:-1])
    WIDTH = BINS[1] - BINS[0]
    POL = np.diff(cpol(BINS)) / WIDTH     # unit-area densities, per bin
    UNPOL = np.diff(cunp(BINS)) / WIDTH
    return fn


set_var("cos3")

GROUPS = [   # W+jets GenTag groups, stack bottom -> top (draw_stage1_mass_by_score_cut.py)
    (r"W+jets other (mode 0,6-10)",         [0, 6, 7, 8, 9, 10], "#5a9e78"),
    (r"W+jets D$\to$K$\pi\pi$ misID (5)",   [5],                 "#e6c229"),
    (r"W+jets genuine D$\to$KK$\pi$ (3+4)", [3, 4],              "#e07a3c"),
    (r"W+jets true D$_s$ (1+2)",            [1, 2],              "#c0392b"),
]
EXTRA = [(r"DY$\to\ell\ell$", "DY_merged", "#4a90c2"), (r"$t\bar{t}$", "TT_merged", "#7f5fbf")]


def p4(a, pre, m):
    px, py, pz = (np.asarray(a[f"{pre}_{c}"], dtype=np.float64) for c in ("px", "py", "pz"))
    return np.stack([np.sqrt(px**2 + py**2 + pz**2 + m**2), px, py, pz], axis=1)


def boost(p, ref):
    """Boost 4-vectors p (N,4) into the rest frame of ref (N,4)."""
    b = ref[:, 1:] / ref[:, :1]
    b2 = np.sum(b**2, axis=1)
    g = 1.0 / np.sqrt(1.0 - b2)
    bp = np.sum(b * p[:, 1:], axis=1)
    e = g * (p[:, 0] - bp)
    k = (g - 1.0) * bp / b2 - g * p[:, 0]
    return np.concatenate([e[:, None], p[:, 1:] + k[:, None] * b], axis=1)


def cos3(u, v):
    return np.sum(u * v, axis=1) / np.linalg.norm(u, axis=1) / np.linalg.norm(v, axis=1)


def cos_theta_k(a):
    kp, km, pi = p4(a, "Kp", M_K), p4(a, "Km", M_K), p4(a, "pi", M_PI)
    assert np.all(np.asarray(a["Kp_charge"]) == -np.asarray(a["Km_charge"]))
    pos = (np.asarray(a["Kp_charge"]) > 0)[:, None]
    kplus, kminus = np.where(pos, kp, km), np.where(pos, km, kp)
    ds = kplus + kminus + pi
    kplus_ds, kminus_ds = boost(kplus, ds), boost(kminus, ds)
    phi_ds = kplus_ds + kminus_ds
    c = cos3(boost(kplus_ds, phi_ds)[:, 1:], phi_ds[:, 1:])
    phi = kplus + kminus   # cross-check: in the phi frame the helicity axis is -pi
    c2 = -cos3(boost(kplus, phi)[:, 1:], boost(pi, phi)[:, 1:])
    assert np.allclose(c, c2, atol=1e-6), np.abs(c - c2).max()
    return c


def load(path, extra, where):
    a = uproot.open(path)["Events"].arrays(list(dict.fromkeys(BASE + extra)), library="np")
    common.check_charge_config(a, False, where)
    m = (common.selection_mask(a) & (a["score_dsmu"] > -1)
         & (np.abs(a["phi_mass"] - M_PHI) < PHI_WIN))
    a = {k: v[m] for k, v in a.items()}
    a["c"] = cos_theta_k(a)
    a["u"] = a["c"] ** 3
    print(f"{where}: {m.size:,} rows -> {m.sum():,} selected")
    return a


def load_years(name, extra, where):
    parts = [load(f"{PRED}/{y}/{name}.root", extra, f"{where} {y}") for y in YEARS]
    return {k: np.concatenate([p[k] for p in parts]) for k in parts[0]}


def hist(u, w):
    return (np.histogram(u, BINS, weights=w)[0],
            np.sqrt(np.histogram(u, BINS, weights=w**2)[0]))


def draw_signal():
    a = load(f"{PRED}/Signal_merged.root", ["Ds_match", "channel"], "Signal (flat Prediction)")
    w, match = a["weight"], a["Ds_match"] == 1
    for v in VARS:
        a["u"] = set_var(v)(a["c"])
        draw_signal_one(a, w, match)


def draw_signal_one(a, w, match):
    fig, axes = plt.subplots(1, 2, figsize=(20, 9), layout="constrained")
    for ax, (ch, name) in zip(axes, [(0, r"H$\to$D$_s$W"), (1, r"H$\to$D$_s^*$W")]):
        mm = (a["channel"] == ch) & match
        h, e = hist(a["u"][mm], w[mm])
        hep.histplot(h, BINS, yerr=e, ax=ax, histtype="errorbar", color="C3", marker="o",
                     label=rf"D$_s$ truth-matched, N={h.sum():.3g}")
        hep.histplot(h.sum() * POL * WIDTH, BINS, ax=ax, histtype="step", color="C3", ls="--",
                     label=r"ideal longit. $\phi$ ($\frac{3}{2}\cos^2\theta'_K$), matched N")
        ax.set_xlabel(XLABEL)
        ax.set_ylabel(f"Events / {WIDTH:.2f}")
        ax.set_xlim(BINS[0], BINS[-1])
        ax.set_ylim(0, ax.get_ylim()[1] * 1.6)
        ax.legend(fontsize=15, loc="upper left", title=name, title_fontsize=17)
    hep.cms.label(ax=axes[0], data=False, text="Preliminary", rlabel="2022 (13.6 TeV)")
    fig.suptitle(f"reco {XLABEL}" + r" (K$^+$ in $\phi$ frame vs $\phi$ in D$_s$ frame); 2022+2022EE signal, "
                 r"$\mu$ sel + b veto + $|M_{KK}-M_\phi|<20$ MeV; MC weight = skim weight", fontsize=16)
    out = common.fig_path("features", f"phi_helicity_{VAR}K_signal_2022.png")
    fig.savefig(out)
    print(out)


def mc_weight(a, dy):
    w = a["weight"] * common.br_reweight(a)
    return w * common.dy_jetbin_sf(a) if dy else w


def draw_bkg():
    thr, _ = common.stage1_threshold(dict(key=KEY, tool="DNN", seed=42, eff_sig=0.90))
    print(f"stage-1 eps90 threshold: score_dsmu > {thr:.6f}")
    cuts = [(None, "no cut"), (thr, r"stage-1 $\varepsilon_{sig}$=90%")]
    gt = ["cand_gen_mode", "cand_gen_common_hf_pdgId", "era"]
    sig = load(f"{PRED}/Signal_merged.root", ["Ds_match"], "Signal (flat Prediction)")
    data = load_years("Data_OS_merged", [], "Data_OS")
    W = load_years("WtoLNu2Jets_merged", gt, "W+jets")
    W["w"] = mc_weight(W, False)
    part = sum(np.isin(W["cand_gen_mode"], mo).sum() for _, mo, _ in GROUPS)
    assert part == len(W["u"]), "GenTag groups do not partition W+jets"
    ext = {}
    for lab, name, col in EXTRA:
        X = load_years(name, gt + (["jet_bin"] if name == "DY_merged" else []), name)
        X["w"] = mc_weight(X, name == "DY_merged")
        ext[name] = X
    assert np.all(np.abs(data["Ds_mass"] - M_DS) >= SR_HALF), "OS data not blinded?"

    comps = []   # (label, colour, sample, component mask), stack order bottom -> top
    for lab, name, colr in EXTRA:
        comps.append((lab, colr, ext[name], np.ones(len(ext[name]["u"]), bool)))
    for lab, modes, colr in GROUPS:
        comps.append((lab, colr, W, np.isin(W["cand_gen_mode"], modes)))

    print(f"keep(|cos theta'_K| > 0.5): signal matched (no cut) "
          f"{sig['weight'][(sig['Ds_match'] == 1) & (np.abs(sig['c']) > 0.5)].sum() / sig['weight'][sig['Ds_match'] == 1].sum():.3f}")
    for v in VARS:
        fn = set_var(v)
        for X in (sig, data, W, *ext.values()):
            X["u"] = fn(X["c"])
        draw_bkg_one(cuts, sig, data, comps)


def draw_bkg_one(cuts, sig, data, comps):
    def sb(X):
        return np.abs(X["Ds_mass"] - M_DS) >= SR_HALF

    fig = plt.figure(figsize=(20, 17), layout="constrained")
    outer = gridspec.GridSpec(1, len(cuts), figure=fig)
    for col, (t, lbl) in enumerate(cuts):
        inner = gridspec.GridSpecFromSubplotSpec(3, 1, subplot_spec=outer[col],
                                                 height_ratios=[3, 1, 3.2], hspace=0.06)
        ax, rax, sax = (fig.add_subplot(inner[i]) for i in range(3))

        def cut(X):
            return np.ones(len(X["u"]), bool) if t is None else (X["score_dsmu"] > t)

        # ---- absolute, Ds-mass sideband: data vs MC stack ----
        bottom, var = np.zeros(len(BC)), np.zeros(len(BC))
        for lab, colr, X, cm in comps:
            m = cm & cut(X) & sb(X)
            h, e = hist(X["u"][m], X["w"][m])
            ax.bar(BC, h, width=WIDTH, bottom=bottom, color=colr, alpha=0.75, edgecolor="none",
                   label=f"{lab}  N={h.sum():,.0f}")
            bottom, var = bottom + h, var + e**2
        mc_e = np.sqrt(var)
        ax.bar(BC, 2 * mc_e, width=WIDTH, bottom=bottom - mc_e, fill=False, hatch="////",
               edgecolor="grey", lw=0, label="MC stat.")
        hd = np.histogram(data["u"][cut(data)], BINS)[0]
        ax.errorbar(BC, hd, yerr=np.sqrt(hd), fmt="s", color="black", ms=5,
                    label=f"OS data  N={hd.sum():,}  (MC {bottom.sum():,.0f})")
        ax.set_xlim(BINS[0], BINS[-1])
        ax.set_ylim(0, max(hd.max(), bottom.max()) * 1.6)
        ax.set_ylabel(f"Events / {WIDTH:.2f}")
        ax.tick_params(labelbottom=False)
        ax.legend(fontsize=11, ncol=2, loc="upper left",
                  title=rf"{lbl}; D$_s$-mass sideband ($|M-M_{{D_s}}|\geq40$ MeV), absolute",
                  title_fontsize=13)
        hep.cms.label(ax=ax, data=True, text="Preliminary", rlabel=f"{LUMI_FB:.1f} fb$^{{-1}}$ (13.6 TeV)",
                      fontsize=16)
        with np.errstate(invalid="ignore", divide="ignore"):
            r = np.where(bottom > 0, hd / bottom, np.nan)
            re = np.where(bottom > 0, np.sqrt(hd) / bottom, np.nan)
            rel = np.where(bottom > 0, mc_e / bottom, 0)
        over = r > RATIO_YMAX
        rax.errorbar(BC[~over], r[~over], yerr=re[~over], fmt="s", color="black", ms=4)
        if over.any():
            rax.plot(BC[over], np.full(over.sum(), RATIO_YMAX * 0.95), "^", color="red")
            rax.text(0.02, 0.85, f"{over.sum()} bin(s) above {RATIO_YMAX}", transform=rax.transAxes,
                     color="red", fontsize=11)
        rax.stairs(1 + rel, BINS, baseline=1 - rel, fill=True, color="grey", alpha=0.3)
        rax.axhline(1, color="red", lw=1)
        rax.set_ylim(0, RATIO_YMAX)
        rax.set_xlim(BINS[0], BINS[-1])
        rax.set_ylabel("data / MC", fontsize=14)
        rax.tick_params(labelbottom=False)
        print(f"[{lbl}] sideband data {hd.sum():,}  MC {bottom.sum():,.1f}  data/MC per bin: "
              + " ".join(f"{x:.2f}" for x in r))

        # ---- shapes, unit area ----
        ms = cut(sig) & (sig["Ds_match"] == 1)
        h = np.histogram(sig["u"][ms], BINS, weights=sig["weight"][ms])[0]
        hep.histplot(h / h.sum() / WIDTH, BINS, ax=sax, histtype="fill", alpha=0.35, color="grey",
                     label=r"signal (D$_s$ truth-matched)")
        sax.stairs(POL, BINS, color="grey", ls=":", lw=1.5, label=r"longit. $\phi$ ($\frac{3}{2}\cos^2$ in cos)")
        sax.stairs(UNPOL, BINS, color="black", ls=":", lw=1.5, label=r"flat in $\cos$ (unpolarised)")
        for lab, colr, X, cm in comps:
            m = cm & cut(X) & ~sb(X)
            h = np.histogram(X["u"][m], BINS, weights=X["w"][m])[0]
            hep.histplot(h / h.sum() / WIDTH, BINS, ax=sax, histtype="step", color=colr, lw=2,
                         label=f"{lab} [SR]  N={h.sum():,.0f}, {m.sum():,} rows")
            print(f"[{lbl}] SR {lab}: rows {m.sum():,}  N={h.sum():,.1f}  "
                  + "  ".join(f"keep(|cos|>{c})={X['w'][m & (np.abs(X['c']) > c)].sum() / h.sum():.3f}" for c in (0.5, 0.6)))
        print(f"[{lbl}] signal matched: " + "  ".join(
            f"keep(|cos|>{c})={sig['weight'][ms & (np.abs(sig['c']) > c)].sum() / sig['weight'][ms].sum():.3f}" for c in (0.5, 0.6))
            + "  | OS data sideband: " + "  ".join(
            f"keep(|cos|>{c})={(np.abs(data['c'][cut(data)]) > c).mean():.3f}" for c in (0.5, 0.6)))
        sax.errorbar(BC, hd / hd.sum() / WIDTH, yerr=np.sqrt(hd) / hd.sum() / WIDTH, fmt="s",
                     color="black", ms=5, label="OS data [sideband]")
        sax.set_xlim(BINS[0], BINS[-1])
        sax.set_ylim(0, SHAPE_YMAX)
        sax.set_xlabel(XLABEL)
        sax.set_ylabel(r"$\frac{1}{N}\,dN/d$" + XLABEL)
        sax.legend(fontsize=11, ncol=2, loc="upper left",
                   title=r"normalised to unit area; MC components in D$_s$-mass SR ($\pm$40 MeV)",
                   title_fontsize=13)
    fig.suptitle(f"reco {XLABEL}, " + rf"data/bkg {YTXT} OS (signal 2022); $\mu$ sel + b veto + $|M_{{KK}}-M_\phi|<20$ MeV; "
                 f"stage-1 {KEY}; MC weight = skim weight x BR rw x DY jet-bin SF (DY)", fontsize=16)
    out = common.fig_path("features", f"phi_helicity_{VAR}K_bkg_{YTAG}.png")
    fig.savefig(out)
    print(out)


# ---------------- --sculpt: does a |cos theta'_K| cut sculpt the Ds mass? ----------------
# Metric (memory feedback_sculpting_measure): inside ONE background component, the pass
# fraction r(M) = N(|cos|>t) / N(all) per Ds_mass bin. No sculpting <=> r is flat in M, i.e.
# r in the SR agrees with the sideband linear fit (|pull| < 2) and the double ratio
# D = r_SR / r_adjSB is 1 within 2 sigma. Components: non-resonant (modes 0,6-10 of W+jets,
# DY, tt -- the clean test), mode 5 (K->pi misID reflection), modes 3+4 (genuine D->KKpi; D+ ->
# phi pi is P->VP, so enriched by construction). Data: OS sideband only (blinded), compared
# with the all-mode MC r(M) on the same sideband to validate the MC.
SC_BINS = np.round(np.linspace(M_DS - 0.3, M_DS + 0.3, 31), 6)
SC_BC = 0.5 * (SC_BINS[1:] + SC_BINS[:-1])
SC_SR = np.abs(SC_BC - M_DS) < SR_HALF
SC_ADJ = (~SC_SR) & (np.abs(SC_BC - M_DS) < 0.10)   # adjacent sidebands, 40-100 MeV away
SC_T = (0.5, 0.7)


def pass_frac(mass, c, w, t, bins=SC_BINS):
    """Per-bin pass fraction and its error (weighted: pass and fail parts are independent)."""
    p = np.abs(c) > t
    hp = np.histogram(mass[p], bins, weights=w[p])[0]
    hf = np.histogram(mass[~p], bins, weights=w[~p])[0]
    vp = np.histogram(mass[p], bins, weights=w[p] ** 2)[0]
    vf = np.histogram(mass[~p], bins, weights=w[~p] ** 2)[0]
    return hp, hf, vp, vf


def frac(hp, hf, vp, vf, sel=None):
    if sel is not None:
        hp, hf, vp, vf = hp[sel].sum(), hf[sel].sum(), vp[sel].sum(), vf[sel].sum()
    n = hp + hf
    with np.errstate(invalid="ignore", divide="ignore"):
        r = hp / n
        e = np.sqrt(vp * (1 - r) ** 2 + vf * r ** 2) / np.abs(n)
    return r, e


def sb_fit(r, e):
    """Weighted linear fit of r(M) on the sideband bins; returns (a, b, cov) for r = a + b (M - M_Ds)."""
    ok = (~SC_SR) & np.isfinite(r) & (e > 0)
    x, y, wt = SC_BC[ok] - M_DS, r[ok], 1 / e[ok] ** 2
    A = np.stack([np.ones_like(x), x], axis=1)
    cov = np.linalg.inv(A.T @ (A * wt[:, None]))
    a, b = cov @ (A.T @ (wt * y))
    chi2 = np.sum(wt * (y - a - b * x) ** 2)
    return a, b, cov, chi2, ok.sum() - 2


def sc_metrics(name, h, lbl, t):
    hp, hf, vp, vf = h
    r_sr, e_sr = frac(hp, hf, vp, vf, SC_SR)
    r_sb, e_sb = frac(hp, hf, vp, vf, SC_ADJ)
    D = r_sr / r_sb
    eD = D * np.hypot(e_sr / r_sr, e_sb / r_sb)
    r, e = frac(hp, hf, vp, vf)
    a, b, cov, chi2, ndf = sb_fit(r, e)
    pull = (r_sr - a) / np.hypot(e_sr, np.sqrt(cov[0, 0]))
    print(f"  [{lbl}] |cos|>{t} {name:28s} N_SR={hp[SC_SR].sum() + hf[SC_SR].sum():10.1f}  r_SR={r_sr:.4f}+-{e_sr:.4f}  "
          f"r_adjSB={r_sb:.4f}+-{e_sb:.4f}  D={D:.3f}+-{eD:.3f} ({(D - 1) / eD:+.1f}sig)  "
          f"SBfit r(M_Ds)={a:.4f} pull={pull:+.1f}sig  slope={b:+.3f}+-{np.sqrt(cov[1, 1]):.3f}/GeV  chi2/ndf={chi2:.1f}/{ndf}")
    return r, e, a, b


def draw_sculpt():
    thr, _ = common.stage1_threshold(dict(key=KEY, tool="DNN", seed=42, eff_sig=0.90))
    cuts = [(None, "no cut"), (thr, r"stage-1 $\varepsilon_{sig}$=90%")]
    gt = ["cand_gen_mode", "cand_gen_common_hf_pdgId", "era"]
    data = load_years("Data_OS_merged", [], "Data_OS")
    mc = []
    for name in ("WtoLNu2Jets_merged", "DY_merged", "TT_merged"):
        X = load_years(name, gt + (["jet_bin"] if name == "DY_merged" else []), name)
        X["w"] = mc_weight(X, name == "DY_merged")
        mc.append(X)
    M = {k: np.concatenate([X[k] for X in mc]) for k in ("Ds_mass", "c", "w", "score_dsmu", "cand_gen_mode")}
    assert np.all(np.abs(data["Ds_mass"] - M_DS) >= SR_HALF), "OS data not blinded?"
    comps = [("non-resonant (mode 0,6-10)", [0, 6, 7, 8, 9, 10], "#5a9e78"),
             (r"misID D$\to$K$\pi\pi$ (mode 5)", [5], "#e6c229"),
             (r"genuine D$\to$KK$\pi$ (mode 3+4)", [3, 4], "#e07a3c")]
    t0 = SC_T[0]
    fig, axes = plt.subplots(4, 2, figsize=(20, 26), layout="constrained")
    for col, (t, lbl) in enumerate(cuts):
        mcut = np.ones(len(M["c"]), bool) if t is None else M["score_dsmu"] > t
        dcut = np.ones(len(data["c"]), bool) if t is None else data["score_dsmu"] > t
        print(f"== {lbl}")
        for tt in SC_T:
            for name, modes, _ in comps:
                m = mcut & np.isin(M["cand_gen_mode"], modes)
                sc_metrics(name, pass_frac(M["Ds_mass"][m], M["c"][m], M["w"][m], tt), lbl, tt)
            m = mcut & np.isin(M["cand_gen_mode"], [1, 2])
            sc_metrics("true Ds (mode 1+2), reference", pass_frac(M["Ds_mass"][m], M["c"][m], M["w"][m], tt), lbl, tt)
        # row 0: non-resonant mass spectrum, all vs pass
        ax = axes[0, col]
        m = mcut & np.isin(M["cand_gen_mode"], comps[0][1])
        hp, hf, vp, vf = pass_frac(M["Ds_mass"][m], M["c"][m], M["w"][m], t0)
        ax.stairs(hp + hf, SC_BINS, color="black", lw=2, label="all")
        ax.stairs(hp, SC_BINS, color="#5a9e78", fill=True, alpha=0.6, label=rf"$|\cos\theta'_K|>{t0}$")
        ax.axvspan(M_DS - SR_HALF, M_DS + SR_HALF, color="grey", alpha=0.15)
        ax.set_ylim(0, (hp + hf).max() * 1.4)
        ax.set_ylabel("Events / 20 MeV")
        ax.legend(fontsize=14, loc="upper left", title=f"{lbl}; MC non-resonant (mode 0,6-10), W+jets+DY+tt",
                  title_fontsize=14)
        # row 1: r(M) non-resonant with sideband fit
        for row, sel in ((1, comps[:1]), (2, comps[1:])):
            ax = axes[row, col]
            for name, modes, colr in sel:
                m = mcut & np.isin(M["cand_gen_mode"], modes)
                hp, hf, vp, vf = pass_frac(M["Ds_mass"][m], M["c"][m], M["w"][m], t0)
                r, e = frac(hp, hf, vp, vf)
                ax.errorbar(SC_BC, r, yerr=e, fmt="o", color=colr, ms=5, label=name)
                if row == 1:
                    a, b, cov, chi2, ndf = sb_fit(r, e)
                    xs = np.linspace(SC_BINS[0], SC_BINS[-1], 50)
                    ax.plot(xs, a + b * (xs - M_DS), color=colr, ls="--",
                            label=f"sideband linear fit, $\\chi^2$/ndf={chi2:.1f}/{ndf}")
            ax.axvspan(M_DS - SR_HALF, M_DS + SR_HALF, color="grey", alpha=0.15)
            ax.axvline(1.8696, color="green", ls=":")
            ax.set_ylim(0, 1)
            ax.set_ylabel(rf"pass fraction $|\cos\theta'_K|>{t0}$")
            ax.legend(fontsize=13, loc="upper left")
        # row 3: data OS sideband vs MC all modes, sideband only
        ax = axes[3, col]
        sbm = np.abs(M["Ds_mass"] - M_DS) >= SR_HALF
        hp, hf, vp, vf = pass_frac(M["Ds_mass"][mcut & sbm], M["c"][mcut & sbm], M["w"][mcut & sbm], t0)
        r, e = frac(hp, hf, vp, vf)
        ax.errorbar(SC_BC[~SC_SR], r[~SC_SR], yerr=e[~SC_SR], fmt="o", color="#5a9e78", ms=5,
                    label="MC all modes (W+jets+DY+tt), sideband")
        dm = dcut
        ones = np.ones(dm.sum())
        hp, hf, vp, vf = pass_frac(data["Ds_mass"][dm], data["c"][dm], ones, t0)
        r, e = frac(hp, hf, vp, vf)
        ax.errorbar(SC_BC[~SC_SR], r[~SC_SR], yerr=e[~SC_SR], fmt="s", color="black", ms=5,
                    label="OS data, sideband")
        ax.axvspan(M_DS - SR_HALF, M_DS + SR_HALF, color="grey", alpha=0.15)
        ax.axvline(1.8696, color="green", ls=":")
        ax.set_ylim(0, 1)
        ax.set_ylabel(rf"pass fraction $|\cos\theta'_K|>{t0}$")
        ax.legend(fontsize=13, loc="upper left")
        for ax in axes[:, col]:
            ax.set_xlim(SC_BINS[0], SC_BINS[-1])
            ax.set_xlabel(r"$M(K^+K^-\pi^\pm)$ [GeV]")
    for row in range(4):
        hep.cms.label(ax=axes[row, 0], data=(row == 3), text="Preliminary",
                      rlabel=f"{LUMI_FB:.1f} fb$^{{-1}}$ (13.6 TeV)", fontsize=14)
    fig.suptitle(rf"Ds-mass sculpting test of $|\cos\theta'_K|>{t0}$: per-bin pass fraction, {YTXT} OS; "
                 r"$\mu$ sel + b veto + $|M_{KK}-M_\phi|<20$ MeV; MC weight = skim weight x BR rw x DY SF",
                 fontsize=15)
    out = common.fig_path("features", f"phi_helicity_sculpt_{YTAG}.png")
    fig.savefig(out)
    print(out)


if __name__ == "__main__":
    if "--sculpt" in sys.argv:
        draw_sculpt()
    elif "--bkg" in sys.argv:
        draw_bkg()
    else:
        draw_signal()
