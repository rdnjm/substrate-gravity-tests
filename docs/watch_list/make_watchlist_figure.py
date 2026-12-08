"""Figure for the watch list: (a) Janse figure of merit vs the Oppenheim-window closing bands; (b) whole-body
information-noise reach vs localisation length. Runs watchlist_thresholds.py for all numbers."""
import runpy, io, contextlib
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

with contextlib.redirect_stdout(io.StringIO()):
    T = runpy.run_path("watchlist_thresholds.py", run_name="__main__")


def make(style_fn=None, out="watchlist_reach.png"):
    if style_fn:
        style_fn()
    FC = T["FOMCLOSE"]
    disc = [v for (m, _), d in FC.items() if m == "discrete" for v in d.values()]
    nonl = [v for (m, _), d in FC.items() if m == "nonlocal" for v in d.values()]
    S_th = T["S_th"]
    fom_angeli = S_th * T["nuclei"](2.55, 190.2)
    fom_fab = (1e-18) ** 2 * T["nuclei"](1e-6, 197)
    fom_magis = (1e-14 * 9.80665) ** 2 * 1e6
    pts = [  # label, FOM, kind (measured/planned), relative?
        ("Westphal '21\nmg pendulum", 1.15e4, "m", False), ("Fuchs '24\nlevitated magnet", 5.92, "m", False),
        ("Gisler '22\nnanowire", 0.298, "m", False), ("LISA Pathfinder", 1.78e-5, "m", True),
        ("Asenbaum '17\natom interf.", 2.41e-11, "m", True), ("mK pendulum\n(Angeli spec)", fom_angeli, "p", False),
        ("1e-18 m/s²/√Hz\n1 mg Au", fom_fab, "p", False), ("MAGIS-100\ninitial spec", fom_magis, "p", True)]
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.3), gridspec_kw=dict(width_ratios=[1.25, 1], wspace=0.42))
    ax = axs[0]
    cD, cN = "#c46b2e", "#2f6fa8"
    ax.axhspan(min(disc), max(disc), color=cD, alpha=0.18, lw=0)
    ax.axhspan(min(nonl), max(nonl), color=cN, alpha=0.18, lw=0)
    x = np.arange(len(pts))
    for i, (lab, f, k, rel) in enumerate(pts):
        mk = "o" if k == "m" else "D"
        ax.plot(i, f, mk, ms=5.5, mfc="white" if rel else "0.15", mec="0.15", mew=1.0, zorder=3)
    ax.set_yscale("log"); ax.set_ylim(1e-24, 1e6)
    ax.set_yticks([1e-24, 1e-18, 1e-12, 1e-6, 1, 1e6])
    ax.set_xticks(x); ax.set_xticklabels([p[0] for p in pts], rotation=60, ha="right")
    ax.axvline(4.5, color="0.6", lw=0.6, ls=":")
    ax.text(2.0, 3e5, "measured", ha="center", fontsize=7, color="0.3")
    ax.text(6.0, 3e5, "planned / spec", ha="center", fontsize=7, color="0.3")
    ax.text(7.45, np.sqrt(min(disc) * max(disc)), "discrete\nwindow closes", color=cD, fontsize=6.5, ha="right", va="center")
    ax.text(7.45, np.sqrt(min(nonl) * max(nonl)), "non-local\nwindow closes", color=cN, fontsize=6.5, ha="right", va="center")
    ax.set_ylabel("FOM$_{D2}$ = $S_a N$ (m² s⁻³)")
    ax.set_title("Oppenheim windows close below the bands", loc="left")
    ax.text(-0.4, 3e-23, "open marker: relative measurement\n(validity questioned by Janse et al.)", fontsize=6, color="0.35")
    ax.margins(x=0.06)

    ax = axs[1]
    rc = T["nc"].RC
    lam_now = T["lambda_int"]("D2", rc)
    dxNa = 133e-9
    lam_mda = T["SC"]["Na 1 MDa"]["LamD2"] / -np.expm1(-dxNa ** 2 / (4 * rc ** 2))
    lam_lpf = T["lam_force"](1.74e-15 / np.sqrt(2), 1.928, 196, 1.0, rc)
    lam_pend = T["lam_force"](np.sqrt(S_th), 2.55, 190.2, 1.0, rc)
    ax.loglog(rc * 1e9, lam_now, color="0.1", lw=1.6, label="cluster interferometer today (Pedalino 2026)")
    ax.loglog(rc * 1e9, lam_mda, color="0.1", lw=1.1, ls="--", label="1 MDa clusters at 25 m/s (outlook, undated)")
    m9 = T["SC"]["MAQRO 1e9"]["LamD2"]
    ax.hlines(m9, 1, 30, color="0.1", lw=1.1, ls="-.", label="space interferometer, 10⁹ u, 100 s (illustrative)")
    ax.loglog(rc * 1e9, lam_lpf, color="#7a5195", lw=1.2, label="LISA Pathfinder (free test mass)")
    ax.loglog(rc * 1e9, lam_pend, color="#7a5195", lw=1.0, ls=":", label="mK pendulum spec (only if the bob counts as a body)")
    ref = T["ref"]
    ax.axhline(ref["grav_hi"], color="#b5651d", lw=0.8)
    ax.text(1.3e5, ref["grav_hi"] * 3, "gravity-strength\nreference", fontsize=6, color="#b5651d", ha="center")
    ax.legend(loc="upper left", bbox_to_anchor=(-0.02, -0.2), frameon=False, fontsize=6, handlelength=2.6)
    ax.set_xlim(1, 1e6); ax.set_ylim(1e-14, 1e8)
    ax.set_yticks([1e-12, 1e-8, 1e-4, 1, 1e4, 1e8]); ax.set_xticks([1, 1e2, 1e4, 1e6])
    ax.set_xticklabels(["1 nm", "100 nm", "10 µm", "1 mm"])
    ax.set_xlabel("localisation length $r_c$")
    ax.set_ylabel("largest allowed Λ per atom (s⁻¹)")
    ax.set_title("Whole-body noise: lower is a stronger bound", loc="left")
    for a, L in zip(axs, "ab"):
        a.text(-0.2, 1.06, L, transform=a.transAxes, fontweight="bold", fontsize=10)
    fig.savefig(out, dpi=300, bbox_inches="tight")
    return fig


if __name__ == "__main__":
    make()
