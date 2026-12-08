"""W helicity angle theta_mu: charged lepton in the W rest frame vs the W flight direction in
the H rest frame. H (spin 0) -> Ds (spin 0) W forces the W to helicity 0 (longitudinal):
dN/dcos = (3/4)(1 - cos^2) = (3/4) sin^2. Transverse: (3/8)(1 + cos^2). Unpolarised: flat.

--gen: signal MC truth check (raw signal nano, GenPart). W = the charged lepton + neutrino
whose mother is a W (direct daughters, before FSR; any flavour e/mu/tau), H = last-copy H
(status 62). Tests whether the signal MC actually carries the W polarisation -- the
fragment decays H -> W Ds with a Pythia addChannel, which may decay the W isotropically.

    source /afs/cern.ch/work/k/kakang/miniconda3/etc/profile.d/conda.sh
    conda activate ds_dnn
    python3 draw_w_helicity.py --gen
    python3 draw_w_helicity.py [--years=2022,2023]   # reco, cos(theta_mu)

Reco (default): neutrino px, py = met_pt_corr / met_phi_corr; pz from the W-mass constraint
with check_dsmunu_mass.nu_pz (smaller |pz|; real part when complex -- never chosen by m(H));
mu = stored direction at mu_pt_corr; Ds = Ds_px/py/pz at Ds_mass; H = Ds + mu + nu (for DsstW
the photon is missing, so the "H" frame is slightly off). Cross-check: in the W frame the
helicity axis is -Ds, cos(theta_mu) == -cos(mu, Ds) after a direct lab -> W boost (asserted).
Same selection, files, weights and two-row layout as draw_phi_helicity_signal.py --bkg
(sideband absolute data vs MC + ratio; unit-area shapes with MC components in the Ds SR).
Signal lines split into W->mu and W->tau->mu (both Ds_match & mu_match): the tau-daughter
muon does not follow the W helicity.
"""
import glob
import sys

import awkward as ak
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mplhep as hep
import uproot

import matplotlib.gridspec as gridspec

import draw_phi_helicity_signal as phk
from draw_phi_helicity_signal import boost, cos3, common
from check_dsmunu_mass import nu_pz, M_MU

plt.style.use(hep.style.CMS)
NANO = "/eos/home-k/kakang/H2DW/Analysis/NanoMVA/MC"
ERAS = ["2022", "2022EE"]
CHANNELS = [("Signal_DsW_H_phipimu", r"H$\to$D$_s$W"), ("Signal_DsstW_H_phipimu", r"H$\to$D$_s^*$W")]
GEN = ["GenPart_pdgId", "GenPart_status", "GenPart_genPartIdxMother",
       "GenPart_pt", "GenPart_eta", "GenPart_phi", "GenPart_mass"]
CBINS = np.linspace(-1, 1, 21)


def p4(pt, eta, phi, m):
    px, py, pz = pt * np.cos(phi), pt * np.sin(phi), pt * np.sinh(eta)
    return np.stack([np.sqrt(px**2 + py**2 + pz**2 + m**2), px, py, pz], axis=1)


def pick(a, mask):
    """4-vector of the single particle per event selected by mask (events must have exactly one)."""
    return p4(*(ak.to_numpy(ak.firsts(a[f"GenPart_{v}"][mask])).astype(np.float64)
                for v in ("pt", "eta", "phi", "mass")))


def gen_cos(sample):
    out, nbad, ntot = [], 0, 0
    for era in ERAS:
        for f in sorted(glob.glob(f"{NANO}/{era}/{sample}/output_*.root")):
            a = uproot.open(f)["Events"].arrays(GEN)
            pid, mo = abs(a["GenPart_pdgId"]), a["GenPart_genPartIdxMother"]
            mo_pid = abs(a["GenPart_pdgId"][ak.where(mo >= 0, mo, 0)])
            from_w = (mo >= 0) & (mo_pid == 24)
            lep = from_w & ((pid == 11) | (pid == 13) | (pid == 15))
            nu = from_w & ((pid == 12) | (pid == 14) | (pid == 16))
            h = (pid == 25) & (a["GenPart_status"] == 62)
            ok = ak.to_numpy((ak.sum(lep, 1) == 1) & (ak.sum(nu, 1) == 1) & (ak.sum(h, 1) == 1))
            ntot += len(ok)
            nbad += int((~ok).sum())
            a, lep, nu, h = a[ok], lep[ok], nu[ok], h[ok]
            L, N, H = pick(a, lep), pick(a, nu), pick(a, h)
            W = L + N
            w_h, l_h = boost(W, H), boost(L, H)
            out.append(cos3(boost(l_h, w_h)[:, 1:], w_h[:, 1:]))
    print(f"{sample}: {ntot:,} events, {nbad:,} without exactly 1 W-lepton + 1 W-neutrino + 1 last-copy H")
    return np.concatenate(out)


def ref_cos(kind):   # unit-area bin contents on CBINS
    lo, hi = CBINS[:-1], CBINS[1:]
    F = {"long": lambda c: 0.75 * (c - c**3 / 3), "trans": lambda c: 0.375 * (c + c**3 / 3),
         "flat": lambda c: 0.5 * c}[kind]
    return F(hi) - F(lo)


def draw_gen():
    fig, axes = plt.subplots(1, 2, figsize=(20, 9), layout="constrained", squeeze=False)
    for col, (sample, name) in enumerate(CHANNELS):
        c = gen_cos(sample)
        n = len(c)
        # <cos^2>: long 1/5, trans 2/5, flat 1/3  ->  f_L = (2/5 - <c^2>) / (1/5) for a long/trans mix
        f_l = (0.4 - np.mean(c**2)) / 0.2
        print(f"{sample}: <cos^2> = {np.mean(c**2):.4f} (long 0.2000, flat 0.3333, trans 0.4000)"
              f" -> f_L (long/trans mix) = {f_l:.3f}")
        for row, (x, bins, ref, xl) in enumerate([(c, CBINS, ref_cos, r"gen $\cos\theta_\ell$")]):
            ax = axes[row, col]
            h = np.histogram(x, bins)[0]
            hep.histplot(h, bins, yerr=np.sqrt(h), ax=ax, histtype="errorbar", color="black",
                         marker="o", label=f"signal MC, N={n:,} events")
            for kind, lab, colr in [("long", r"longitudinal $\frac{3}{4}\sin^2$", "C3"),
                                    ("trans", r"transverse $\frac{3}{8}(1+\cos^2)$", "C0"),
                                    ("flat", "unpolarised (flat in cos)", "grey")]:
                hep.histplot(n * ref(kind), bins, ax=ax, histtype="step", color=colr, ls="--", label=lab)
            ax.set_xlabel(xl)
            ax.set_ylabel(f"Events / {bins[1] - bins[0]:.2f}")
            ax.set_xlim(bins[0], bins[-1])
            ax.set_ylim(0, ax.get_ylim()[1] * 1.4)
            ax.legend(fontsize=15, loc="upper left", title=f"{name}; " + r"$\langle\cos^2\rangle$"
                      + f"={np.mean(c**2):.3f}", title_fontsize=16)
    hep.cms.label(ax=axes[0, 0], data=False, text="Preliminary", rlabel="2022 (13.6 TeV)")
    fig.suptitle(r"gen W helicity: charged lepton (W daughter, e/$\mu$/$\tau$) in W frame vs W direction "
                 "in H frame; raw signal nano 2022+2022EE, no selection, unweighted", fontsize=16)
    out = common.fig_path("features", "w_helicity_gen_signal_2022.png")
    fig.savefig(out)
    print(out)


def cos_theta_mu(a):
    f = lambda k: np.asarray(a[k], dtype=np.float64)
    k = f("mu_pt_corr") / f("mu_pt")
    mpx, mpy, mpz = k * f("mu_px"), k * f("mu_py"), k * f("mu_pz")
    mu = np.stack([np.sqrt(mpx**2 + mpy**2 + mpz**2 + M_MU**2), mpx, mpy, mpz], axis=1)
    nux, nuy = f("met_pt_corr") * np.cos(f("met_phi_corr")), f("met_pt_corr") * np.sin(f("met_phi_corr"))
    pz1, pz2, cplx = nu_pz(np.stack([mpx, mpy, mpz, mu[:, 0]]), nux, nuy)
    pz = np.where(np.abs(pz1) < np.abs(pz2), pz1, pz2)
    nu = np.stack([np.sqrt(nux**2 + nuy**2 + pz**2), nux, nuy, pz], axis=1)
    dpx, dpy, dpz, dm = f("Ds_px"), f("Ds_py"), f("Ds_pz"), f("Ds_mass")
    ds = np.stack([np.sqrt(dpx**2 + dpy**2 + dpz**2 + dm**2), dpx, dpy, dpz], axis=1)
    W = mu + nu
    H = W + ds
    w_h, mu_h = boost(W, H), boost(mu, H)
    c = cos3(boost(mu_h, w_h)[:, 1:], w_h[:, 1:])
    c2 = -cos3(boost(mu, W)[:, 1:], boost(ds, W)[:, 1:])
    assert np.allclose(c, c2, atol=1e-5), np.abs(c - c2).max()
    return c, cplx


RECO_COLS = ["mu_px", "mu_py", "mu_pz", "mu_pt", "mu_pt_corr", "met_pt_corr", "met_phi_corr",
             "Ds_px", "Ds_py", "Ds_pz"]


def rload(path, extra, where):
    parts = ([phk.load(path, RECO_COLS + extra, where)] if path.endswith(".root") else
             [phk.load(f"{phk.PRED}/{y}/{path}.root", RECO_COLS + extra, f"{where} {y}") for y in phk.YEARS])
    a = {k: np.concatenate([p[k] for p in parts]) for k in parts[0]}
    c, cplx = cos_theta_mu(a)
    a["u"] = c    # plotted variable: cos(theta_mu)
    a["c"] = c
    print(f"  {where}: complex nu pz {100 * cplx.mean():.1f}%")
    return a


# reco variables drawn (cos only -- user 2026-12-08): name -> (transform, bins, reference fn, x label, shape ymax)
RVARS = {
    "cos": (lambda c: c, CBINS, ref_cos, r"$\cos\theta_\mu$", 1.6),
}


def draw_reco():
    thr, _ = common.stage1_threshold(dict(key=phk.KEY, tool="DNN", seed=42, eff_sig=0.90))
    cuts = [(None, "no cut"), (thr, r"stage-1 $\varepsilon_{sig}$=90%")]
    gt = ["cand_gen_mode", "cand_gen_common_hf_pdgId", "era"]
    sig = rload(f"{phk.PRED}/Signal_merged.root", ["Ds_match", "mu_match", "Gen_W_lep_pdgId"],
                "Signal (flat Prediction)")
    data = rload("Data_OS_merged", [], "Data_OS")
    W = rload("WtoLNu2Jets_merged", gt, "W+jets")
    W["w"] = phk.mc_weight(W, False)
    ext = {}
    for lab, name, col in phk.EXTRA:
        X = rload(name, gt + (["jet_bin"] if name == "DY_merged" else []), name)
        X["w"] = phk.mc_weight(X, name == "DY_merged")
        ext[name] = X
    comps = [(lab, colr, ext[name], np.ones(len(ext[name]["u"]), bool)) for lab, name, colr in phk.EXTRA]
    comps += [(lab, colr, W, np.isin(W["cand_gen_mode"], modes)) for lab, modes, colr in phk.GROUPS]
    assert sum(cm.sum() for _, _, X, cm in comps if X is W) == len(W["u"])
    sb = lambda X: np.abs(X["Ds_mass"] - phk.M_DS) >= phk.SR_HALF
    smatch = (sig["Ds_match"] == 1) & (sig["mu_match"] == 1)
    glep = np.abs(sig["Gen_W_lep_pdgId"])
    sig_lines = [(r"signal W$\to\mu$ (matched, W pol. as gen.)", smatch & (glep == 13), "black", "-"),
                 (r"signal W$\to\tau\to\mu$ (matched, W pol. as gen.)", smatch & (glep == 15), "dimgrey", "--")]

    for v in RVARS:
        for X in (sig, data, W, *ext.values()):
            X["u"] = RVARS[v][0](X["c"])
        draw_reco_one(v, cuts, sig, data, comps, sig_lines, sb)


def draw_reco_one(v, cuts, sig, data, comps, sig_lines, sb):
    _, B, ref, xlab, ymax = RVARS[v]
    BC, WD = 0.5 * (B[1:] + B[:-1]), B[1] - B[0]
    fig = plt.figure(figsize=(20, 17), layout="constrained")
    outer = gridspec.GridSpec(1, len(cuts), figure=fig)
    for col, (t, lbl) in enumerate(cuts):
        inner = gridspec.GridSpecFromSubplotSpec(3, 1, subplot_spec=outer[col],
                                                 height_ratios=[3, 1, 3.2], hspace=0.06)
        ax, rax, sax = (fig.add_subplot(inner[i]) for i in range(3))
        cut = (lambda X: np.ones(len(X["u"]), bool)) if t is None else (lambda X, t=t: X["score_dsmu"] > t)
        hw = lambda x, w: (np.histogram(x, B, weights=w)[0], np.histogram(x, B, weights=w**2)[0])

        bottom, var = np.zeros(len(BC)), np.zeros(len(BC))
        for lab, colr, X, cm in comps:
            m = cm & cut(X) & sb(X)
            h, hv2 = hw(X["u"][m], X["w"][m])
            ax.bar(BC, h, width=WD, bottom=bottom, color=colr, alpha=0.75, edgecolor="none",
                   label=f"{lab}  N={h.sum():,.0f}")
            bottom, var = bottom + h, var + hv2
        mc_e = np.sqrt(var)
        ax.bar(BC, 2 * mc_e, width=WD, bottom=bottom - mc_e, fill=False, hatch="////",
               edgecolor="grey", lw=0, label="MC stat.")
        hd = np.histogram(data["u"][cut(data)], B)[0]
        ax.errorbar(BC, hd, yerr=np.sqrt(hd), fmt="s", color="black", ms=5,
                    label=f"OS data  N={hd.sum():,}  (MC {bottom.sum():,.0f})")
        ax.set_xlim(B[0], B[-1])
        ax.set_ylim(0, max(hd.max(), bottom.max()) * 1.6)
        ax.set_ylabel(f"Events / {WD:.2f}")
        ax.tick_params(labelbottom=False)
        ax.legend(fontsize=11, ncol=2, loc="upper left",
                  title=rf"{lbl}; D$_s$-mass sideband ($|M-M_{{D_s}}|\geq40$ MeV), absolute", title_fontsize=13)
        hep.cms.label(ax=ax, data=True, text="Preliminary",
                      rlabel=f"{phk.LUMI_FB:.1f} fb$^{{-1}}$ (13.6 TeV)", fontsize=16)
        with np.errstate(invalid="ignore", divide="ignore"):
            r = np.where(bottom > 0, hd / bottom, np.nan)
            re = np.where(bottom > 0, np.sqrt(hd) / bottom, np.nan)
            rel = np.where(bottom > 0, mc_e / bottom, 0)
        over = r > phk.RATIO_YMAX
        rax.errorbar(BC[~over], r[~over], yerr=re[~over], fmt="s", color="black", ms=4)
        if over.any():
            rax.plot(BC[over], np.full(over.sum(), phk.RATIO_YMAX * 0.95), "^", color="red")
            rax.text(0.02, 0.85, f"{over.sum()} bin(s) above {phk.RATIO_YMAX}", transform=rax.transAxes,
                     color="red", fontsize=11)
        rax.stairs(1 + rel, B, baseline=1 - rel, fill=True, color="grey", alpha=0.3)
        rax.axhline(1, color="red", lw=1)
        rax.set_ylim(0, phk.RATIO_YMAX)
        rax.set_xlim(B[0], B[-1])
        rax.set_ylabel("data / MC", fontsize=14)
        rax.tick_params(labelbottom=False)
        print(f"[{lbl}] sideband data {hd.sum():,}  MC {bottom.sum():,.1f}  data/MC per bin: "
              + " ".join(f"{x:.2f}" for x in r))

        def keep(c, w):
            return "  ".join(f"keep(|cos|<{x})={w[np.abs(c) < x].sum() / w.sum():.3f}" for x in (0.5, 0.7)) \
                + f"  <cos^2>={np.sum(w * c**2) / w.sum():.3f}"

        for lab, m0, colr, ls in sig_lines:
            m = m0 & cut(sig)
            h = np.histogram(sig["u"][m], B, weights=sig["weight"][m])[0]
            sax.stairs(h / h.sum() / WD, B, color=colr, ls=ls, lw=2.5, label=lab)
            print(f"[{lbl}] {lab}: rows {m.sum():,}  " + keep(sig["c"][m], sig["weight"][m]))
        for kind, lab, colr in [("long", r"longit. W ($\frac{3}{4}\sin^2$)", "C3"),
                                ("trans", r"transv. W ($\frac{3}{8}(1+\cos^2)$)", "C0"),
                                ("flat", "flat in cos", "grey")]:
            sax.stairs(ref(kind) / WD, B, color=colr, ls=":", lw=1.5, label=lab)
        for lab, colr, X, cm in comps:
            m = cm & cut(X) & ~sb(X)
            h = np.histogram(X["u"][m], B, weights=X["w"][m])[0]
            hep.histplot(h / h.sum() / WD, B, ax=sax, histtype="step", color=colr, lw=2,
                         label=f"{lab} [SR]  N={h.sum():,.0f}, {m.sum():,} rows")
            print(f"[{lbl}] SR {lab}: rows {m.sum():,}  N={h.sum():,.1f}  " + keep(X["c"][m], X["w"][m]))
        md = cut(data)
        print(f"[{lbl}] OS data sideband: " + keep(data["c"][md], np.ones(md.sum())))
        sax.errorbar(BC, hd / hd.sum() / WD, yerr=np.sqrt(hd) / hd.sum() / WD, fmt="s",
                     color="black", ms=5, label="OS data [sideband]")
        sax.set_xlim(B[0], B[-1])
        sax.set_ylim(0, ymax)
        sax.set_xlabel(xlab)
        sax.set_ylabel(r"$\frac{1}{N}\,dN/d$" + xlab)
        sax.legend(fontsize=9, ncol=2, loc="upper left",
                   title=r"normalised to unit area; MC components in D$_s$-mass SR ($\pm$40 MeV)",
                   title_fontsize=13)
    fig.suptitle(f"reco {xlab}" + r" ($\mu$ in W frame vs W in D$_s\mu\nu$ frame; $\nu_z$ from $m_W$), "
                 f"data/bkg {phk.YTXT} OS (signal 2022, W polarisation as generated); " r"$\mu$ sel + b veto + $|M_{KK}-M_\phi|<20$ MeV; "
                 f"MC weight = skim weight x BR rw x DY SF", fontsize=15)
    out = common.fig_path("features", f"w_helicity_{v}_mu_reco_{phk.YTAG}.png")
    fig.savefig(out)
    print(out)


if __name__ == "__main__":
    if "--gen" in sys.argv:
        draw_gen()
    else:
        draw_reco()
