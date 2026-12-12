#!/usr/bin/env python3
"""Paper Fig. 3: mixed-composition fit with the main emission model (Sachs elastic + inelastic + pion cascade).

    python fig_mixed_fit_paper.py --variants results_vc3/variant_profiles_inel.csv --pred results_vc3/pred_full3.npz --out paper_fig3_mixed_fit.png

--variants: directory with <NAME>_{fine,coarse}/fits.csv from 10_mixed_fit.py, or a profiles CSV (variant, k, D)
            such as results_vc3/variant_profiles_inel.csv
--pred:     11_predict.py output for log_a = nan, -0.3, 0.0 (EPOS-LHC, main model)
"""
import argparse, os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

VARIANTS = [("INEL", "EPOS-LHC", dict(color="#d07a14", lw=1.8, zorder=5)),
            ("F3_SIB", "Sibyll 2.1", dict(color="#1f4e9c", lw=1.1)),
            ("F3_QGS", "QGSJetII-04", dict(color="#6a3d9a", lw=1.1)),
            ("F3_lo19", None, dict(color="0.6", lw=0.7)), ("F3_nosig", None, dict(color="0.6", lw=0.7)),
            ("F3_xp1", None, dict(color="0.6", lw=0.7)), ("F3_xm1", None, dict(color="0.6", lw=0.7))]
SPECIES_COL = {"p": "#c0392b", "He": "#7f8c8d", "N": "#27ae60", "Si": "#2980b9", "Fe": "#8e44ad"}


def profile(vdir, name):
    if vdir.endswith(".csv"):                        # compact profiles: columns variant, k, D (k = -99 for no lattice)
        p = pd.read_csv(vdir); p = p[p.variant == name].set_index("k").D
        return (p.drop(-99.0) - p.loc[-99.0]).sort_index()
    f = pd.concat([pd.read_csv(os.path.join(vdir, f"{name}_{g}", "fits.csv")) for g in ("fine", "coarse")])
    f["k"] = f.log_a.fillna(-99.0).round(1)
    p = f.groupby("k").D.min()
    return (p.drop(-99.0) - p.loc[-99.0]).sort_index()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--variants", required=True); ap.add_argument("--pred", required=True); ap.add_argument("--out", required=True)
    a = ap.parse_args()
    P = np.load(a.pred)
    plt.rcParams.update({"font.size": 8, "axes.titlesize": 8, "axes.labelsize": 8, "legend.fontsize": 6.5,
                         "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.spines.top": False, "axes.spines.right": False})
    fig = plt.figure(figsize=(7.2, 4.6))
    gs = fig.add_gridspec(2, 3, hspace=0.45, wspace=0.42)
    ax = fig.add_subplot(gs[0, :2])
    for name, lab, st in VARIANTS:
        if a.variants.endswith(".csv"):
            if name not in set(pd.read_csv(a.variants).variant):
                continue
        elif not os.path.exists(os.path.join(a.variants, f"{name}_fine", "fits.csv")):
            continue
        q = profile(a.variants, name)
        ax.plot(q.index, q.values, label=lab if lab else None, **st)
    ax.plot([], [], color="0.6", lw=0.7, label="EPOS-LHC variants")
    ax.axhline(3.84, color="k", lw=0.6, ls=":")
    ax.text(-1.48, 4.3, r"$\Delta = 3.84$", fontsize=6.5)
    ax.set_xlim(-1.5, 0.5); ax.set_ylim(-2, 30)
    ax.set_xlabel(r"$\log_{10}(a/l_{\rm P})$"); ax.set_ylabel(r"$\Delta(-2\ln L)$")
    ax.set_title("Profile over source models and energy scale", loc="left")
    ax.legend(loc="upper left", frameon=False, ncol=2)
    # spectrum counts
    axs = fig.add_subplot(gs[0, 2])
    cJ, NJ = P["cJ"], P["NJ"]
    axs.errorbar(cJ, NJ, yerr=np.sqrt(NJ), fmt="o", ms=2.5, color="k", lw=0.8, zorder=6, label="Auger")
    sp = [str(s) for s in P["species"]]
    mu = P["LI|mu_species"]
    for i, s in enumerate(sp):
        if mu[i].sum() > 1e-3 * mu.sum():
            axs.plot(cJ, mu[i], color=SPECIES_COL.get(s, "0.5"), lw=0.7, label=s)
    styles = {"LI": ("k", "-", "no lattice"), "-0.3": ("#d07a14", "-", r"$\log_{10}(a/l_{\rm P}) = -0.3$"),
              "+0.0": ("0.5", "--", r"$\log_{10}(a/l_{\rm P}) = 0$")}
    for tag, (c, ls, lab) in styles.items():
        axs.plot(cJ, P[f"{tag}|mu_species"].sum(0), color=c, ls=ls, lw=1.1)
    axs.set_yscale("log"); axs.set_ylim(0.5, 4e4)
    axs.set_xlabel(r"$\log_{10}(E/{\rm eV})$"); axs.set_ylabel("events per bin")
    axs.set_title("Spectrum", loc="left"); axs.legend(frameon=False, fontsize=5.5, loc="lower left", title="no lattice, by species", title_fontsize=5.5)
    for j, (key, lab, err) in enumerate([("Xmax", r"$\langle X_{\max}\rangle$ [g cm$^{-2}$]", "xm_Xerr"),
                                         ("sigma", r"$\sigma(X_{\max})$ [g cm$^{-2}$]", "xm_Serr")]):
        axx = fig.add_subplot(gs[1, j])
        obs = P["xm_X"] if key == "Xmax" else P["xm_S"]
        axx.errorbar(P["xm_lgE"], obs, yerr=P[err], fmt="o", ms=2.5, color="k", lw=0.8, zorder=6)
        for tag, (c, ls, lab_) in styles.items():
            axx.plot(P["xm_lgE"], P[f"{tag}|{key}"], color=c, ls=ls, lw=1.1, label=lab_)
        if key == "Xmax":
            axx.legend(frameon=False, loc="upper left", fontsize=6)
        axx.set_xlabel(r"$\log_{10}(E/{\rm eV})$"); axx.set_ylabel(lab)
        axx.set_title(r"$\langle X_{\max}\rangle$ (EPOS-LHC)" if key == "Xmax" else r"$\sigma(X_{\max})$ (EPOS-LHC)", loc="left")
    axl = fig.add_subplot(gs[1, 2])
    for tag, (c, ls, _) in styles.items():
        axl.plot(P["xm_lgE"], P[f"{tag}|lnA"], color=c, ls=ls, lw=1.1)
    axl.set_xlabel(r"$\log_{10}(E/{\rm eV})$"); axl.set_ylabel(r"$\langle\ln A\rangle$ at Earth"); axl.set_title("Mean log mass", loc="left")
    for axx, l in zip(fig.axes, "abcde"):
        axx.text(-0.12, 1.06, l, transform=axx.transAxes, fontweight="bold", fontsize=10, va="bottom")
    fig.savefig(a.out, dpi=300, bbox_inches="tight")
    print("wrote", a.out)


if __name__ == "__main__":
    main()
