"""Build modular_locality_results.csv and modular_locality.png from mlt_results/ (run after modular_locality_test.py)."""
import os, json
import numpy as np, pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
import modular_locality_test as mlt
import mlt_core as mc
import first_law_response as flr

RES = mlt.RES


def load_all():
    parts = [pd.read_csv(os.path.join(RES, f)) for f in ("real_main.csv", "real_n2048.csv", "real_l128.csv")
             if os.path.exists(os.path.join(RES, f))]
    return pd.concat(parts, ignore_index=True)


def results_table(D):
    keep = ["part", "N", "lam", "alpha", "l", "mu", "mu_loc", "mu_perp", "phi_state", "D_all", "D_loc", "D_perp", "phi",
            "base_ratio", "G8_pass", "verdict", "D90", "range_resolved", "s_profile", "r_centred", "e_centred",
            "eloc_centred", "eperp_centred", "eedge_centred", "eint_centred", "probe_phi_bumps", "probe_phi_terms",
            "probe_phi_all", "probe_loc_all", "beff_edge", "beff_edge2", "beff_centre", "dS_centred", "dK_centred",
            "G5_src", "G5_dS_rel", "G5_dK_rel"]
    gates = [c for c in D.columns if c.startswith("gate_")]
    return D[[c for c in keep if c in D.columns] + gates]


def profiles_l64():
    out = {}
    for al in mlt.ALPHAS:
        ring = flr.Ring(1024, mlt.LAM, al)
        K = mlt.exact_kernel(1024, mlt.LAM, al, 64)
        A = mlt.analyse(ring, 64, K["W"], K["U"], K["om"])
        out[al] = ((A["X"] - A["A"]) / 64.0, A["beff_ratio"])
    return out


COL = {3.25: "#1b6ca8", 3.5: "#c4443f", 3.75: "#d9a21b"}
GREY = "#7a7a7a"
CLS_COL = {"N1": "#4c72b0", "N2": "#55a868", "N3": "#8172b2", "N4": "#937860", "N5": "#64b5cd", "none": "#333333"}


def figure(D, V, prof, repo_prof, panel_letter, fn="modular_locality.png"):
    """D: all real rows; V: planted validation rows; prof: BKM beta_eff/beta at l = 64; repo_prof: repo site-ansatz fit."""
    fig, axs = plt.subplots(2, 3, figsize=(7.2, 4.9))
    lr = D[(D.lam == 0.5)]; l0 = D[(D.lam == 0)]
    # (a) kernel-level discrepancy
    ax = axs[0, 0]
    for N, mk in ((1024, "o"),):
        g0 = l0[l0.N == N].sort_values("l")
        ax.plot(g0.l, g0.mu, "-", color=GREY, marker="s", ms=3, lw=1)
        for al in mlt.ALPHAS:
            g = lr[(lr.N == N) & (lr.alpha == al)].sort_values("l")
            ax.plot(g.l, g.mu_loc, "-", color=COL[al], marker="o", ms=3, lw=1.2)
            ax.plot(g.l, g.mu_perp, "--", color=COL[al], marker="o", ms=3, mfc="white", lw=1)
    ax.set_xscale("log", base=2); ax.set_yscale("log")
    ax.set_xlabel("interval length l"); ax.set_ylabel("BKM distance to BW / ||W||")
    ax.set_title("Kernel gap: local, flat in l", loc="left")
    ax.text(0.97, 0.60, "local part (solid)\nnon-local part (dashed)", transform=ax.transAxes, ha="right", fontsize=6)
    ax.text(0.05, 0.05, "nearest-neighbour chain (total)", transform=ax.transAxes, ha="left", fontsize=6, color=GREY)
    # (b) phi
    ax = axs[0, 1]
    ax.axhspan(0, 0.2, color="#e8f0e8", lw=0); ax.axhspan(0.5, 1.0, color="#f3e6e6", lw=0)
    for al in mlt.ALPHAS:
        g = lr[(lr.N == 1024) & (lr.alpha == al)].sort_values("l")
        ax.plot(g.l, g.phi, "-o", color=COL[al], ms=3, lw=1.2)
        ax.text(g.l.iloc[-1] * 1.12, g.phi.iloc[-1], f"\u03b1={al:g}", color=COL[al], fontsize=6, va="center")
    ax.set_xscale("log", base=2); ax.set_ylim(0, 0.6); ax.set_xlim(12, 256)
    ax.text(14, 0.03, "local reweighting", fontsize=6, color="#3d6b3d")
    ax.text(14, 0.53, "non-local", fontsize=6, color="#8a3b3b")
    ax.set_xlabel("interval length l"); ax.set_ylabel("non-local share \u03c6")
    ax.set_title("\u03c6 at the 0.2 threshold", loc="left")
    # (c) range profile
    ax = axs[0, 2]
    for al in mlt.ALPHAS:
        r = lr[(lr.N == 1024) & (lr.alpha == al) & (lr.l == 64)].iloc[0]
        s = json.loads(r.s_profile); Ds = np.array([int(k) for k in s]); sv = np.array(list(s.values()))
        ax.plot(Ds, np.clip(sv, 1e-5, None), "-o", color=COL[al], ms=3, lw=1.2)
    r0 = l0[(l0.N == 1024) & (l0.l == 64)].iloc[0]
    rn = json.loads(r0.range_norms_state); n1 = rn["-1"]
    Ds0 = np.array([int(k) for k in rn if int(k) >= 0]); v0 = np.array([(rn[str(k)] / n1) ** 2 for k in Ds0])
    ax.plot(Ds0, np.clip(v0, 1e-5, None), "-s", color=GREY, ms=3, lw=1)
    ax.axhline(0.1, color="k", lw=0.6, ls=":")
    ax.set_yscale("log"); ax.set_xscale("symlog", linthresh=1); ax.set_ylim(1e-5, 1.5); ax.set_xlim(-0.2, 60)
    ax.set_xlabel("kernel range D (sites)"); ax.set_ylabel("non-local share left beyond D")
    ax.set_title("Non-local part: range \u2264 2 (l = 64)", loc="left")
    ax.text(0.48, 0.86, "nearest-neighbour chain", transform=ax.transAxes, ha="left", va="center", fontsize=6, color=GREY)
    # (d) beta_eff / beta
    ax = axs[1, 0]
    for al in mlt.ALPHAS:
        x, b = prof[al]
        ax.plot(x, b, "-", color=COL[al], lw=1.2)
        rp = repo_prof[al]
        ax.plot(rp[0], rp[1], "o", color=COL[al], ms=2.5, mfc="white", mew=0.7)
    ax.axhline(1, color=GREY, lw=0.6)
    ax.set_xlabel("position in interval (x - A)/l"); ax.set_ylabel("\u03b2_eff / \u03b2_BW")
    ax.set_title("Edge rise seen in the kernel", loc="left")
    ax.text(0.5, 0.85, "line: BKM projection of exact kernel\nopen: repo response-level fit (site)",
            transform=ax.transAxes, ha="center", fontsize=6)
    # (e) centred-bump excess
    ax = axs[1, 1]
    for al in mlt.ALPHAS:
        g = lr[(lr.N == 1024) & (lr.alpha == al)].sort_values("l")
        ax.plot(g.l, np.abs(g.e_centred), "-o", color=COL[al], ms=3, lw=1.2)
        ax.plot(g.l, np.abs(g.eperp_centred), "--o", color=COL[al], ms=3, mfc="white", lw=1)
    ax.set_xscale("log", base=2); ax.set_yscale("log")
    ax.set_xlabel("interval length l"); ax.set_ylabel("|centred-bump excess|")
    ax.set_title("Probe-level split: excess is local", loc="left")
    ax.text(0.97, 0.97, "total (solid)\nnon-local part (dashed)", transform=ax.transAxes, ha="right", va="top", fontsize=6)
    # (f) planted validation
    ax = axs[1, 2]
    v = V[V.cls != "none"]
    for c in ("N1", "N2", "N3", "N4", "N5"):
        g = v[v.cls == c]
        ax.plot(g.phi_true, g.phi, "o", color=CLS_COL[c], ms=2.5, alpha=0.8, label=c)
    gg = v[v.cls.isin(["N1", "N2", "N3", "N4"])]
    ax.plot(gg.phi_true, gg.probe_phi, "x", color=GREY, ms=2.5, mew=0.6, label="probe level")
    ax.plot([0, 1], [0, 1], color="k", lw=0.6)
    ax.set_xscale("symlog", linthresh=0.01); ax.set_yscale("symlog", linthresh=0.01)
    ax.set_xlim(0, 1.05); ax.set_ylim(0, 1.05)
    ax.set_xlabel("planted non-local share"); ax.set_ylabel("recovered share")
    ax.set_title("Planted shares recovered", loc="left")
    ax.legend(frameon=False, fontsize=5.5, loc="upper left", handletextpad=0.2, borderaxespad=0.2, ncol=2,
              columnspacing=0.6)
    for a_, L in zip(axs.flat, "abcdef"):
        panel_letter(a_, L)
    fig.tight_layout()
    fig.savefig(fn, dpi=300)
    return fig
