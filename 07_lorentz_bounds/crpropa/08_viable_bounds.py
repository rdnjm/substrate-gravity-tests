"""Bounds restricted to spectrum-viable source models, the threshold floor, and the summary figure.

    python 08_viable_bounds.py [--fu results_followup] [--out results_followup/viable_bounds_summary.csv]
                               [--fig ../../figures/uhecr_lattice_crpropa_viable.png]
Inputs (results_followup/): bounds_pair_asym.csv (six standard source models x 3 energy scales, exact pair threshold),
bounds_cut_asym.csv + scan_cut_asym.csv.gz (45-model cutoff scan, energy scale 1), viability.csv (07_viability.py).
A model enters if it is spectrum-viable (07_viability.py) and, for the cutoff scan, flux-viable, not excluded without
LIV, and with Lorentz-invariant photons < 30 % of the Auger limit (the six standard models are all below 0.25).
Floor: observed nucleons at E/A must be below the N -> N gamma threshold 10^19.0376 (a/l_P)^-1/2 eV; E = 10^20.1 eV
(lower edge of the highest non-empty Auger bin, 6 events) at the -14 % energy scale.
"""
import argparse, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
import kit_config as C
import liv_physics as L
import make_crpropa_figure as mcf
from make_followup_figure import prep
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

E_FLOOR = 20.1 - np.log10(1.14)


def floor(A, logE=E_FLOOR):
    return 2 * (L.LOG_ETH_LP["gamma"] - logE + np.log10(A))


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser()
    ap.add_argument("--fu", default=os.path.join(here, "results_followup"))
    ap.add_argument("--out", default=None)
    ap.add_argument("--fig", default=os.path.join(here, "..", "..", "figures", "uhecr_lattice_crpropa_viable.png"))
    a = ap.parse_args()
    f = lambda n: os.path.join(a.fu, n)
    V = pd.read_csv(f("viability.csv")); V["escale_r"] = V.escale.round(4)
    pcols = ["viable_spec", "p_19.5", "p_19.0", "p_18.7"]
    Bs = pd.read_csv(f("bounds_pair_asym.csv"))
    Bs = Bs[(Bs.variant == "all") & (Bs.criterion == "combined")].copy(); Bs["escale_r"] = Bs.escale.round(4)
    Bs = Bs.merge(V[["species", "model", "fp", "escale_r"] + pcols], on=["species", "model", "fp", "escale_r"], how="left")
    Bs["robust"] = Bs.viable_spec.astype(bool)
    Cc = prep(f("bounds_cut_asym.csv"), f("scan_cut_asym.csv.gz")); Cc["escale_r"] = 1.0
    Cc = Cc.merge(V[np.isclose(V.escale_r, 1.0)][["species", "model", "fp"] + pcols], on=["species", "model", "fp"], how="left")
    Cc["robust"] = Cc.viable.astype(bool) & Cc.viable_spec.astype(bool) & ~Cc.li_excluded & (Cc.Rgam_LI < 0.3)
    cols = ["species", "model", "fp", "escale_r", "persistent", "robust"] + pcols
    ALL = pd.concat([Bs[cols], Cc[cols]], ignore_index=True)
    T = []
    for sp, fp in mcf.ORDER:
        A = C.SPECIES[sp][0]
        g = ALL[(ALL.species == sp) & (ALL.fp == fp)]; ok = g[g.robust]
        best = ok.sort_values("p_19.5", ascending=False).iloc[0] if (fp == 1.0 and len(ok)) else None
        T.append(dict(species=sp, fp=fp, n_models=len(g), n_viable=len(ok),
                      strongest=ok.persistent.min() if len(ok) else np.nan,
                      weakest=(np.nan if (len(ok) == 0 or ok.persistent.isna().any()) else ok.persistent.max()),
                      best_model=(best.model if best is not None else ""), best_escale=(best.escale_r if best is not None else np.nan),
                      best_p=(best["p_19.5"] if best is not None else np.nan), best_bound=(best.persistent if best is not None else np.nan),
                      floor_20p1_m14=round(floor(A), 2), floor_20p1=round(floor(A, 20.1), 2),
                      n_viable_19p0=(int((g["p_19.0"] >= 0.003).sum()) if fp == 1.0 else np.nan),
                      n_viable_18p7=(int((g["p_18.7"] >= 0.003).sum()) if fp == 1.0 else np.nan)))
    TT = pd.DataFrame(T)
    TT.to_csv(a.out or f("viable_bounds_summary.csv"), index=False)
    print(TT.to_string(index=False))

    FOC, GR = "#1f5fa8", "#9a9a9a"
    Bm = pd.read_csv(f("bounds_pair_asym.csv"))
    fig, ax = plt.subplots(figsize=(4.8, 4.1))
    ypos = np.arange(len(mcf.ORDER))[::-1]
    for (sp, fp), y in zip(mcf.ORDER, ypos):
        r = TT[(TT.species == sp) & (TT.fp == fp)].iloc[0]
        hi = 3.3 if not np.isfinite(r.weakest) else r.weakest
        if r.n_viable:
            ax.plot([r.strongest, hi], [y, y], "-", color=FOC, lw=1.6, solid_capstyle="butt")
        if fp == 1.0:
            if np.isfinite(r.best_bound):
                ax.plot(r.best_bound, y, "o", color=FOC, ms=4.2, zorder=3)
            ax.plot(r.floor_20p1_m14, y + 0.28, "v", color="k", ms=4, zorder=3)
        ax.plot(mcf.summary(Bm, "all", sp, fp, "combined")[0], y - 0.25, "o", color=GR, mfc="white", ms=3.4, zorder=3)
        ax.text(3.35, y, f"{int(r.n_viable)}/{int(r.n_models)}", fontsize=5.5, va="center", ha="left", color="0.35")
    ax.set_yticks(ypos); ax.set_yticklabels([f"{sp} ({'100' if fp == 1 else '10'} %)" for sp, fp in mcf.ORDER])
    ax.set_xlim(-5.4, 3.3); ax.set_ylim(-0.7, len(mcf.ORDER) - 0.2); ax.axvline(0, color="0.88", lw=0.6, zorder=0)
    ax.set_xlabel("bound on log10(a / l_P)  (excluded above)")
    ax.legend(handles=[Line2D([], [], color=FOC, lw=1.6, label="range over viable models"),
                       Line2D([], [], color=FOC, marker="o", lw=0, ms=4.2, label="best-fitting model (100 %)"),
                       Line2D([], [], color="k", marker="v", lw=0, ms=4, label=r"floor: events at $10^{20.1}$ eV, −14 % scale"),
                       Line2D([], [], color=GR, marker="o", mfc="white", lw=0, ms=3.4, label="v9 main model (not viable: p, He, Fe 100 %)")],
              loc="lower left", bbox_to_anchor=(0.0, 1.01), ncol=2, frameon=False, fontsize=5.5, columnspacing=1.2)
    ax.text(1.005, 1.01, "viable /\nscanned", transform=ax.transAxes, fontsize=5.5, ha="left", va="bottom", color="0.35")
    fig.subplots_adjust(left=0.16, right=0.89, bottom=0.115, top=0.88)
    fig.savefig(a.fig, dpi=300)
    print("wrote", a.fig)


if __name__ == "__main__":
    main()
