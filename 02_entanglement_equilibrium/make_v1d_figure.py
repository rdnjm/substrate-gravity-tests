"""Redraw of figures/entanglement_equilibrium_v1d.png from v1d_precision_N400_N800.csv (added 4 Dec 2026).

The original figure was drawn by
entanglement_equilibrium_v1d.py at N = 400 with two N = 800 points and showed the l = 64 'outside' point at N = 400,
which is round-off (K'_geo ~ 7e-6 there, the ratio changes sign between runs). The CSV holds the review's
recomputation (3 Dec 2026) at N = 400 and 800 for every l, with Richardson-extrapolated derivatives (column mR).
Usage: python make_v1d_figure.py [out.png]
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


def make():
    d = pd.read_csv(os.path.join(HERE, "v1d_precision_N400_N800.csv"))
    fig, ax = plt.subplots(figsize=(3.5, 2.7))
    col = {400: "#9aa5b1", 800: "#1f5fa8"}
    mk = {"inside": "o", "outside": "s"}
    for N in (400, 800):
        ax.axvspan(0.06 * N, 128, color=col[N], alpha=0.10 if N == 400 else 0.0, lw=0)
        for where in ("inside", "outside"):
            s = d[(d["N"] == N) & (d["where"] == where)].sort_values("l")
            ok = ~((N == 400) & (s["where"] == "outside") & (s["l"] == 64))      # round-off point
            ax.plot(s.l[ok], s.mR.abs()[ok], mk[where] + "-", color=col[N], ms=3.5, lw=1,
                    label=f"N = {N}, bump {where}")
            if (~ok).any():
                ax.plot(s.l[~ok], s.mR.abs()[~ok], mk[where], mfc="none", color=col[N], ms=4.5)
    l = np.array([8, 48])
    ax.plot(l, 0.025 / l ** 2, color="0.35", lw=0.8, ls="--")
    ax.text(20, 0.025 / 20 ** 2 * 2.2, "∝ ℓ⁻²", fontsize=8, color="0.35")
    ax.axhline(0.01, color="0.35", lw=0.8, ls=":")
    ax.text(8, 0.0125, "pre-registered 1 % line", fontsize=8, color="0.35", va="bottom")
    ax.text(100, 2.5e-3, "N = 400:\nℓ/N > 0.06", fontsize=7, color="0.45", ha="right", va="top")
    ax.text(64 * 0.92, 3.1e-5, "round-off", fontsize=7, color="0.45", ha="right", va="center")
    ax.set_xscale("log", base=2); ax.set_yscale("log")
    ax.set_xticks([8, 16, 32, 64, 96]); ax.set_xticklabels(["8", "16", "32", "64", "96"])
    ax.set_xlim(7, 110); ax.set_ylim(3e-8, 4e-2)
    ax.set_xlabel("interval length ℓ (sites)")
    ax.set_ylabel("|S′ − K′_geo| / |K′_geo|")
    ax.set_title("First law holds; residual ∝ ℓ⁻² while ℓ/N ≲ 0.06")
    ax.legend(loc="lower left", fontsize=7, ncol=1, handlelength=1.6)
    return fig


if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "..", "figures", "entanglement_equilibrium_v1d.png")
    f = make(); f.savefig(out); print("saved", out)
