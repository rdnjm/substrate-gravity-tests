"""Regenerates figures/information_noise_summary.png from the functions in this folder (plain matplotlib).
(a) heating-bound ratio X(r_c) for each variant/reading; (b) heating-series background; (c) gold-vs-porphyrin reach."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import nonint_checks as nc, information_noise_forecast as fc, thermal_emission as te, information_noise_bounds as bd

GREY = "0.5"
fig, axs = plt.subplots(1, 3, figsize=(8.2, 2.8), gridspec_kw=dict(wspace=0.62))
ax = axs[0]
for lab, c, X, ls in [("D1 entropy, local · Earth", "#1b6ca8", nc.x_r1("D1", 3.0, 56.0, nc.EARTH_W_PER_KG), "-"),
                      ("D2 atoms, local · cryostat", "#d1495b", nc.x_r1("D2", 1.0, 200.0, nc.CRYO_W_PER_KG), "-"),
                      ("D3 bits, local · ice sheet", "#e09f3e", nc.x_r1("D3", nc.PAULING_BITS, 18.0, nc.ICE_W_PER_KG), "-"),
                      ("D1 entropy, whole body · LISA", "#1b6ca8", nc.x_r2_lpf("D1"), "--")]:
    ax.loglog(nc.RC, X, ls, color=c, lw=1.3, label=lab)
ax.axhspan(1, 10, color="0.92", zorder=0); ax.axhline(1, color=GREY, lw=0.6)
for y, t in ((30, "excluded"), (2.0, "marginal"), (0.12, "survives")):
    ax.text(1.5e-9, y, t, fontsize=6, color="0.4")
ax.set_ylim(3e-3, 1e17); ax.set_xlabel("localisation length r_c (m)"); ax.set_ylabel("interferometric ceiling / allowed")
ax.set_title("Local readings excluded by heating", loc="left", fontsize=8); ax.legend(frameon=False, fontsize=6, loc="upper right")
ax = axs[1]; fr = bd.c70_freqs(); S0 = bd.s_modes(fr, 900)[0]
Tf = np.linspace(950, 1900, 50); Sf = np.array([bd.s_modes(fr, T)[0] for T in Tf])
ax.plot(Tf, 1 - np.exp(-56 * 4e-3 * (Sf - S0) / S0), color="#1b6ca8", lw=1.3, label="entropy-like, ceiling")
for shape, ls in (("c70", "--"), ("flat", ":")):
    ax.plot(Tf, [1 - np.exp(te.ln_visibility(T, shape)) for T in Tf], ls, color=GREY, lw=1.2, label=f"emission (σ_abs {shape})")
ax.set_yscale("log"); ax.set_ylim(1e-5, 0.5); ax.set_xlabel("C70 internal temperature (K)"); ax.set_ylabel("visibility loss vs 900 K")
ax.set_title("Emission switches on in the window", loc="left", fontsize=8); ax.legend(frameon=False, fontsize=6, loc="lower right")
ax = axs[2]; sg = np.logspace(-2.3, -0.6, 60)
for tau, c in ((7e-3, "#9ecae1"), (12e-3, "#4292c6"), (25e-3, "#08519c")):
    ax.loglog(sg, [fc.t2_reach(tau, 0.02, s) / fc.CEIL_N for s in sg], color=c, lw=1.3, label=f"τ = {tau*1e3:.0f} ms")
ax.axhline(1, color=GREY, lw=0.6); ax.axvline(0.22, color="#d1495b", lw=0.8, ls="--")
ax.text(0.2, 0.55, "Pedalino\nunexplained\nfactor", fontsize=6, color="#d1495b", ha="right")
ax.set_ylim(0.4, 60); ax.set_xlabel("species-dependent systematic"); ax.set_ylabel("3σ reach / today's ceiling")
ax.set_title("Gold vs porphyrin cannot beat it", loc="left", fontsize=8); ax.legend(frameon=False, fontsize=6, loc="upper left")
for a, L in zip(axs, "abc"):
    a.text(-0.18, 1.06, L, transform=a.transAxes, fontweight="bold", fontsize=10)
out = os.path.join(HERE, "..", "figures", "information_noise_summary.png")
fig.savefig(out, dpi=300, bbox_inches="tight"); print("saved", os.path.normpath(out))
