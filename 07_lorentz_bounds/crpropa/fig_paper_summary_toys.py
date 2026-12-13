#!/usr/bin/env python3
"""Paper Fig. 1 (bounds ordered by assumption) and Fig. 4 (pseudo-data checks) for the main emission model.

    python fig_paper_summary_toys.py --numbers results_vc3/paper_numbers.json --cal results_vc3/calibration --out-dir ../../paper

paper_numbers.json holds the bounds (computed by the analysis scripts); --cal holds 13_toys_analyse.py output
(toys_crossings.csv, toys_t_<a0>.csv, toys_summary.json).
"""
import argparse, json, os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

MAIN_C, PP_C, GREY = "#d07a14", "#1f4e9c", "0.6"
plt.rcParams.update({"font.size": 8, "axes.labelsize": 8, "legend.fontsize": 6.5, "xtick.labelsize": 7, "ytick.labelsize": 7,
                     "axes.spines.top": False, "axes.spines.right": False})


def fig1(N, out):
    rows = [("Threshold floor, any composition up to Fe\n(Auger $10^{20.1}$–$10^{20.2}$ eV bin, −14 % scale)", "floor", N["floor_fe"]),
            ("Mixed-composition fit, EPOS-LHC\n(spectrum, $\\langle X_{\\max}\\rangle$, $\\sigma(X_{\\max})$)", "mixed", None),
            ("Threshold floor if those events are protons", "floor", N["floor_p"]),
            ("Gagnon & Moore (2004), $3\\times10^{20}$ eV hadron,\nconverted to this normalisation", "gm", N["gm"]),
            ("Pure protons, spectrum-viable sources\n(best fit; range over viable models)", "pp", None)]
    fig, ax = plt.subplots(figsize=(6.4, 3.6))
    y = np.arange(len(rows))[::-1]
    for yi, (lab, kind, v) in zip(y, rows):
        if kind == "floor":
            ax.plot(v, yi, marker="v", color="k", ms=7, ls="none")
            ax.plot([v, v + 0.5], [yi, yi], color="k", lw=0.8, ls=":")
        elif kind == "gm":
            ax.plot(v, yi, marker="s", mfc="none", mec=GREY, ms=7, mew=1.2, ls="none")
        elif kind == "mixed":
            ax.plot([N["acc_lo"], N["acc_hi"]], [yi, yi], color=MAIN_C, lw=3, solid_capstyle="butt")
            ax.plot([N["em_lo"], N["em_hi"]], [yi + 0.18, yi + 0.18], color=MAIN_C, lw=1.2, alpha=0.7)
            ax.plot(N["main"], yi, "o", color=MAIN_C, ms=7, zorder=5)
            if "main_sl" in N:    # review round 3: straight-line limit of the lattice orientation (holds for any deflection)
                ax.plot(N["main_sl"], yi, "D", color=MAIN_C, mfc="white", mew=1.4, ms=6.5, zorder=6)
                ax.annotate("", xy=(N["main_sl"], yi - 0.3), xytext=(N["main"], yi - 0.3),
                            arrowprops=dict(arrowstyle="-|>", color=MAIN_C, lw=0.8, shrinkA=0, shrinkB=0))
                ax.text(N["main_sl"] + 0.05, yi - 0.36, "orientation: scrambled → straight-line", fontsize=6, va="center", color=MAIN_C)
            ax.plot(N["fixed_ystar"], yi - 0.16, "o", mfc="none", mec=GREY, ms=5, ls="none")
            ax.text(N["acc_hi"] + 0.08, yi - 0.02, "variants with acceptable fits", fontsize=6, va="center", color=MAIN_C)
            ax.text(N["em_hi"] + 0.08, yi + 0.2, "emission models", fontsize=6, va="center", color=MAIN_C, alpha=0.9)
            ax.text(N["fixed_ystar"] - 0.08, yi - 0.16, "fixed $y^*$ (earlier)", fontsize=6, va="center", ha="right", color=GREY)
        elif kind == "pp":
            ax.plot([N["pp_lo"], N["pp_hi"]], [yi, yi], color=PP_C, lw=3, solid_capstyle="butt")
            ax.plot(N["pp_best"], yi, "o", color=PP_C, ms=7, zorder=5)
    ax.axvline(0, color="0.85", lw=0.8, zorder=0)
    ax.set_yticks(y); ax.set_yticklabels([r[0] for r in rows], fontsize=6.5)
    ax.set_xlim(-4.2, 2.3); ax.set_ylim(-0.6, len(rows) - 0.4)
    ax.set_xlabel(r"upper bound on $\log_{10}(a/l_{\rm P})$ (larger grains excluded)")
    fig.savefig(out, dpi=300, bbox_inches="tight"); plt.close(fig)


def fig4(N, cal, out):
    cr = pd.read_csv(os.path.join(cal, "toys_crossings.csv"))
    fig, ax = plt.subplots(1, 2, figsize=(7.0, 2.7), gridspec_kw=dict(wspace=0.32))
    bins = np.arange(-1.0, 0.65, 0.05)
    ax[0].hist(cr.crossing.clip(-1.0, 0.6), bins=bins, color="0.75", edgecolor="0.4", lw=0.5)
    ax[0].axvline(N["main"], color=MAIN_C, lw=1.6)
    ax[0].text(N["main"] + 0.03, ax[0].get_ylim()[1] * 0.92, f"observed\n{N['main']:+.2f}".replace("-", "−"), color=MAIN_C, fontsize=6.5, va="top")
    ax[0].set_xlabel(r"crossing of $\Delta=3.84$, $\log_{10}(a/l_{\rm P})$"); ax[0].set_ylabel("pseudo-datasets")
    ax[0].set_title(f"No lattice in the data (n = {len(cr)})", loc="left", fontsize=8)
    cols = {"-0.5": "#9ecae1", "-0.4": "#4292c6", "-0.3": MAIN_C, "-0.2": "#6a3d9a"}
    tt = np.linspace(0, 12, 400)
    for a0, c in cols.items():
        fn = os.path.join(cal, f"toys_t_{a0}.csv")
        if not os.path.exists(fn):
            continue
        t = pd.read_csv(fn).t.values
        ax[1].plot(tt, [(t >= x).mean() for x in tt], color=c, lw=1.2, label=f"$a_0$: {a0}".replace("-", "−"))
    for extra, ls in (("alt1", "--"), ("alt2", ":")):
        fn = os.path.join(cal, f"toys_t_-0.3_{extra}.csv")
        if os.path.exists(fn):
            t = pd.read_csv(fn).t.values
            ax[1].plot(tt, [(t >= x).mean() for x in tt], color=MAIN_C, lw=1.0, ls=ls, label=f"−0.3, other truth ({extra[-1]})")
    ax[1].axvline(3.84, color="k", lw=0.6, ls=":"); ax[1].axhline(0.05, color="k", lw=0.6, ls=":")
    ax[1].set_yscale("log"); ax[1].set_ylim(3e-3, 1.05); ax[1].set_xlim(0, 12)
    ax[1].set_xlabel(r"$t = D(a_0)-\min_a D(a)$"); ax[1].set_ylabel(r"fraction with $t$ above value")
    ax[1].set_title("Lattice at $a_0$ in the data", loc="left", fontsize=8)
    ax[1].legend(frameon=False, fontsize=6, loc="upper right")
    for a, l in zip(ax, "ab"):
        a.text(-0.14, 1.04, l, transform=a.transAxes, fontweight="bold", fontsize=10)
    fig.savefig(out, dpi=300, bbox_inches="tight"); plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--numbers", required=True); ap.add_argument("--cal", required=True); ap.add_argument("--out-dir", required=True)
    a = ap.parse_args()
    N = json.load(open(a.numbers))
    fig1(N, os.path.join(a.out_dir, "paper_fig1_hierarchy.png"))
    fig4(N, a.cal, os.path.join(a.out_dir, "paper_fig4_toys.png"))
    print("wrote figures to", a.out_dir)


if __name__ == "__main__":
    main()
