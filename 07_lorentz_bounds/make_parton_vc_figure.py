"""Figure for parton_vc_check.py (added 4 Dec 2026): pion vacuum Cherenkov changes the lattice UHECR bound.
a  pion-VC ceiling p_VC vs grain a = g l_P for the parton-composite lattice (eta_pi = 2.09 eta_p), with the energy of the
   highest Auger bin with events and the Auger E_1/2.
b  proton-excess test statistic vs g, main source, without and with VC, for pure protons and 10 % protons; dashed 2.71.
Reads parton_vc_scan.csv. Usage: python make_parton_vc_figure.py [out.png]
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
BLUE, ORANGE, GREY = "#1f5fa8", "#d9822b", "#7f7f7f"


def make():
    d = pd.read_csv(os.path.join(HERE, "parton_vc_scan.csv"))
    m = d[d.src == "main"]
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 2.9), gridspec_kw=dict(wspace=0.42))
    t = m[m.variant == "trunc"].sort_values("log_g")
    a.plot(t.log_g, t.log_pvc, color="k", lw=1.3)
    a.axhspan(19.662 - 0.116, 19.662 + 0.116, color=GREY, alpha=0.18, lw=0)
    a.text(-2.55, 19.70, "Auger E₁/₂ ± 2σ", fontsize=7, color="0.35", va="bottom")
    a.axhline(20.2, color=GREY, lw=0.8, ls="--")
    a.text(0.95, 20.23, "top Auger bin with events", fontsize=7, color="0.35", ha="right", va="bottom")
    a.set_xlim(-2.6, 1.0); a.set_ylim(19.1, 21.05)
    a.set_xlabel("grain size, log₁₀(a / l_P)"); a.set_ylabel("pion-emission ceiling, log₁₀(p_VC / eV)")
    a.set_title("Protons emit pions above a ceiling")
    for key, col, lab in (("TS_1", BLUE, "pure protons"), ("TS_01", ORANGE, "10 % protons")):
        for var, ls in (("novc", ":"), ("trunc", "-")):
            s = m[m.variant == var].sort_values("log_g")
            b.plot(s.log_g, np.maximum(s[key], 0.03), color=col, ls=ls, lw=1.3 if ls == "-" else 1.0)
    b.plot([], [], color=BLUE, lw=1.3, label="pure protons"); b.plot([], [], color=ORANGE, lw=1.3, label="10 % protons")
    b.plot([], [], color="0.3", ls=":", lw=1.0, label="without pion emission (previous scan)")
    b.plot([], [], color="0.3", ls="-", lw=1.3, label="with pion emission")
    b.axhline(2.71, color=GREY, lw=0.8, ls="--")
    b.text(0.95, 3.2, "exclusion line, 2.71", fontsize=7, color="0.35", ha="right", va="bottom")
    b.axvspan(-1.79, -0.85, color=ORANGE, alpha=0.12, lw=0)
    b.text(-1.32, 1.2e4, "excluded,\n10 % protons", fontsize=7, color=ORANGE, ha="center", va="top")
    b.text(0.98, 0.045, "pure protons:\nexcluded by events\nabove the ceiling", fontsize=6.5,
           color=BLUE, ha="right", va="bottom")
    b.set_yscale("log"); b.set_ylim(0.03, 3e4); b.set_xlim(-2.6, 1.0)
    b.set_xlabel("grain size, log₁₀(a / l_P)"); b.set_ylabel("proton-excess statistic (≥ 10¹⁹·⁷⁵ eV)")
    b.set_title("The proton bound becomes a band")
    b.legend(loc="upper center", bbox_to_anchor=(0.45, -0.2), ncol=2, fontsize=6.5, handlelength=1.8)
    for ax, L in ((a, "a"), (b, "b")):
        ax.text(-0.17, 1.04, L, transform=ax.transAxes, fontweight="bold", fontsize=10)
    return fig


if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "..", "figures", "uhecr_lattice_pion_vc.png")
    f = make(); f.savefig(out); print("saved", out)
