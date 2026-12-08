"""Figure uhecr_lattice_crpropa_bounds.png from results/scan.csv.gz and results/bounds.csv (standalone styling).

    python make_crpropa_figure.py [--results results] [--out ../../figures/uhecr_lattice_crpropa_bounds.png]
"""
import argparse, os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

# STANDALONE_STYLE: explicit rcParams so the committed figure is reproduced without the session's style helper
plt.rcParams.update({"font.size": 8, "axes.titlesize": 8, "axes.labelsize": 8, "xtick.labelsize": 6, "ytick.labelsize": 6,
                     "legend.fontsize": 6, "axes.spines.top": False, "axes.spines.right": False, "xtick.direction": "out",
                     "ytick.direction": "out", "savefig.dpi": 300})
FOC, CMP, REF = "#1f5fa8", "#9a9a9a", "#000000"
ORDER = [(sp, fp) for sp in ("p", "He", "N", "Si", "Fe") for fp in (1.0, 0.1)]
SEMI = {("p", 1.0): -2.1, ("p", 0.1): (-1.80, -0.85), ("Fe", 1.0): 2.64}   # README §6, pion emission only (4 Dec 2026)
XMIN, XMAX = -5.0, 3.2


def summary(B, v, sp, fp, cr):
    g = B[(B.variant == v) & (B.species == sp) & (B.fp == fp) & (B.criterion == cr)]
    m = g[(g.model == "main") & np.isclose(g.escale, 1.0)].persistent.values[0]
    vals = g.persistent.values
    return m, np.nanmin(vals) if np.isfinite(vals).any() else np.nan, (np.nan if np.isnan(vals).any() else vals.max())


def draw(ax, B, crit, ypos, semi=None):
    for (sp, fp), y in zip(ORDER, ypos):
        for v, col, dy, ms in (("all", FOC, 0.15, 4.0), ("handoff", CMP, -0.15, 3.4)):
            m, lo, hi = summary(B, v, sp, fp, crit)
            if np.isnan(m) and np.isnan(lo):
                ax.text(XMAX - 0.05, y + dy, "no bound", fontsize=5.5, ha="right", va="center", color=col)
                continue
            ax.plot([lo, XMAX if np.isnan(hi) else hi], [y + dy, y + dy], "-", color=col, lw=1.6 if v == "all" else 1.1)
            if np.isnan(hi):
                ax.annotate("", xy=(XMAX, y + dy), xytext=(XMAX - 0.35, y + dy), arrowprops=dict(arrowstyle="->", color=col, lw=0.9))
            if not np.isnan(m):
                ax.plot(m, y + dy, "o", color=col, ms=ms, mfc=col if v == "all" else "white", mec=col, zorder=3)
    for (sp, fp), x in (semi or {}).items():
        y = ypos[ORDER.index((sp, fp))]
        xs = np.atleast_1d(x)
        if xs.size == 2:
            ax.plot(xs, [y, y], "-", color=REF, lw=0.8); ax.plot(xs, [y, y], "|", color=REF, ms=5)
        else:
            ax.plot(xs, [y], "x", color=REF, ms=5, mew=1.1, zorder=4)
    ax.set_xlim(XMIN, XMAX); ax.axvline(0, color="0.85", lw=0.6, zorder=0)
    ax.set_xlabel("bound on log10(a / l_P)")


def main():
    ap = argparse.ArgumentParser()
    here = os.path.dirname(os.path.abspath(__file__))
    ap.add_argument("--results", default=os.path.join(here, "results"))
    ap.add_argument("--out", default=os.path.join(here, "..", "..", "figures", "uhecr_lattice_crpropa_bounds.png"))
    a = ap.parse_args()
    S = pd.read_csv(os.path.join(a.results, "scan.csv.gz"))
    B = pd.read_csv(os.path.join(a.results, "bounds.csv"))
    fig = plt.figure(figsize=(7.2, 4.0))
    axA = fig.add_axes([0.075, 0.13, 0.27, 0.76])
    axB = fig.add_axes([0.445, 0.13, 0.265, 0.76])
    axC = fig.add_axes([0.725, 0.13, 0.265, 0.76], sharey=axB)
    for v, col, lw in (("all", FOC, 1.6), ("handoff", CMP, 1.2)):
        g = S[(S.variant == v) & (S.species == "p") & (S.model == "main") & (S.fp == 1.0) & np.isclose(S.escale, 1.0)].sort_values("log_a")
        axA.plot(g.log_a, np.clip(g.Rgam, 1e-4, 1e6), "-", color=col, lw=lw)
        axA.plot(g.log_a, np.clip(g.TS / 3.84, 1e-4, 1e6), "--", color=col, lw=lw * 0.8)
    axA.axhline(1, color="k", lw=0.6)
    axA.set_yscale("log"); axA.set_ylim(1e-4, 3e5); axA.set_xlim(-6.6, 1.2)
    axA.set_xlabel("log10(a / l_P)"); axA.set_ylabel("criterion / exclusion threshold")
    axA.set_title("Protons only: photons exclude first", loc="left")
    axA.text(-6.4, 1.7, "excluded above", fontsize=6)
    axA.text(-6.3, 2e1, "photon flux /\nAuger limit (solid)", fontsize=6, ha="left", color="0.25")
    axA.text(-1.9, 4e-4, "spectrum TS / 3.84\n(dashed)", fontsize=6, ha="left", color="0.25")
    axA.legend(handles=[Line2D([], [], color=FOC, lw=1.6, label="all four channels"),
                        Line2D([], [], color=CMP, lw=1.2, label="pion emission only")], loc="upper left", frameon=False)
    ypos = np.arange(len(ORDER))[::-1]
    draw(axB, B, "combined", ypos)
    draw(axC, B, "spec", ypos, SEMI)
    axB.set_yticks(ypos)
    axB.set_yticklabels([f"{sp} ({'100' if fp == 1 else '10'} %)" for sp, fp in ORDER])
    axB.set_ylim(-0.7, len(ORDER) - 0.3)
    plt.setp(axC.get_yticklabels(), visible=False)
    axB.set_title("Spectrum and photons", loc="left"); axC.set_title("Spectrum shape only", loc="left")
    axC.legend(handles=[Line2D([], [], color=FOC, marker="o", lw=1.6, ms=4, label="all channels"),
                        Line2D([], [], color=CMP, marker="o", mfc="white", lw=1.1, ms=3.4, label="pion only"),
                        Line2D([], [], color=REF, marker="x", lw=0, ms=5, label="semi-analytic\n(handoff)")],
               loc="lower left", frameon=False)
    axB.text(XMIN + 0.1, -0.6, "← allowed     excluded →", fontsize=6, color="0.3")
    for ax, l in ((axA, "a"), (axB, "b"), (axC, "c")):
        ax.text(-0.12 if ax is not axA else -0.2, 1.04, l, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom")
    fig.savefig(a.out, dpi=300)
    print("wrote", a.out)


if __name__ == "__main__":
    main()
