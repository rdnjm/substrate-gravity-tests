"""Redraw of figures/hfs_checks.png from committed tables (added 4 Dec 2026).

The original figure had no committed plotting code, showed the superseded
energy-basis N = 12 chain point (0.390) and a panel-a title the review found too narrow. This version reads:
  a  hfs_probe_site_alpha.csv      seed-mean alpha at each probe site, 4 graphs, N = 10, 30 seeds
  b  hfs_size_alpha.csv (N <= 10, energy basis, 30 seeds) and hfs_size_alpha_pauli.csv (exact Pauli-string Lanczos:
     N = 12, 10 seeds; N = 40, 30 chain / 6 ladder seeds), probe Z_0; error bars are standard errors over seeds.
Usage: python make_hfs_figure.py [out.png]
"""
import os, sys
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 8,
                     "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.spines.top": False, "axes.spines.right": False,
                     "legend.frameon": False, "axes.titlelocation": "left", "savefig.dpi": 400,
                     "savefig.bbox": "tight", "xtick.direction": "out", "ytick.direction": "out"})
COL = {"chain10": "#7f8c99", "ladder2x5": "#1f5fa8", "diag0": "#6aa3d8", "diag1": "#c2701b"}
NAME = {"chain10": "chain (1×10)", "ladder2x5": "ladder (2×5)", "diag0": "ladder + diagonal at end",
        "diag1": "ladder + diagonal in middle"}


def make():
    site = pd.read_csv(os.path.join(HERE, "hfs_probe_site_alpha.csv")).set_index("graph")
    size = pd.read_csv(os.path.join(HERE, "hfs_size_alpha.csv"))
    exact = pd.read_csv(os.path.join(HERE, "hfs_size_alpha_pauli.csv"))
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 2.8), gridspec_kw=dict(wspace=0.32, width_ratios=[1.25, 1]))
    x = np.arange(10)
    for g in ("chain10", "ladder2x5", "diag0", "diag1"):
        a.plot(x, site.loc[g, [str(i) for i in x]].values, "o-", color=COL[g], ms=3.5, lw=1, label=NAME[g])
    a.set_xticks(x); a.set_xlabel("probe site (Z on site i)"); a.set_ylabel("operator-growth exponent α")
    a.set_ylim(0.3, 1.02); a.set_title("Ladders outgrow the chain at every site")
    a.legend(loc="upper left", bbox_to_anchor=(0.0, 1.0), ncol=2, fontsize=7, handlelength=1.4, columnspacing=1.0)
    a.text(9.3, 0.31, "N = 10, 30 seeds", fontsize=7, color="0.4", ha="right", va="bottom")
    for topo, g in (("chain", "chain10"), ("ladder", "ladder2x5")):
        s = size[(size.topo == topo) & (size.n <= 10)].sort_values("n")
        b.errorbar(s.n, s["mean"], yerr=s.se, fmt="o-", color=COL[g], ms=3.5, lw=1, capsize=2, label=f"{topo}, energy basis")
        e = exact[exact.topo == topo].sort_values("n")
        b.errorbar(e.n, e["mean"], yerr=e.se, fmt="s", mfc="white", color=COL[g], ms=4.5, capsize=2,
                   label=f"{topo}, exact Pauli strings")
    b.set_xscale("log", base=2); b.set_xticks([6, 8, 10, 12, 20, 40]); b.set_xticklabels(["6", "8", "10", "12", "20", "40"])
    b.set_xlabel("system size N (sites)"); b.set_ylim(0.3, 1.02)
    b.set_title("End-probe exponent is size-converged")
    b.legend(loc="upper left", ncol=2, fontsize=7, handlelength=1.4, columnspacing=1.0)
    for ax, L in ((a, "a"), (b, "b")):
        ax.text(-0.13 if L == "a" else -0.16, 1.03, L, transform=ax.transAxes, fontweight="bold", fontsize=10)
    return fig


if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "..", "figures", "hfs_checks.png")
    f = make(); f.savefig(out); print("saved", out)
