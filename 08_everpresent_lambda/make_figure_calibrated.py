"""figures/everpresent_lambda_desi.png with the mock-calibrated H2 limit (added 4 Dec 2026).

Panel a as in make_figure_annotated.py (H1, Model 1: Delta_1 per alpha; 1M-seed points open). Panel b adds the
Neyman-calibrated 95 % threshold t95(alpha) from mock_calibration.py (1,000 mocks per alpha; band = bootstrap 16-84 %)
and the calibrated alpha_95 where the data statistic crosses it; the asymptotic thresholds 3.84 and 2.71 are kept as
dashed reference lines.
Usage: python make_figure_calibrated.py [out.png]
"""
import os, re, sys, json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 8,
                     "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.spines.top": False, "axes.spines.right": False,
                     "legend.frameon": False, "axes.titlelocation": "left", "savefig.dpi": 400,
                     "savefig.bbox": "tight", "xtick.direction": "out", "ytick.direction": "out"})
FOC, SN, GREY, CAL = "#2b6cb0", "#d97706", "#7f7f7f", "#111111"


def make():
    res = json.load(open(os.path.join(HERE, "everpresent_results.json")))
    rows = res["H1"]["rows"]; a1 = np.array([r["alpha"] for r in rows]); D1 = np.array([r["Delta1"] for r in rows])
    a2 = np.array(res["H2"]["alpha"]); lam = np.array(res["H2"]["lam"])
    cal = json.load(open(os.path.join(HERE, "mock_calibration_results.json")))
    ac = np.array(cal["alpha"]); t95 = np.array(cal["t95"])
    lo, hi = np.array(cal["t95_boot16"]), np.array(cal["t95_boot84"]); a95 = cal["alpha95_calibrated"]
    conv = {}
    for line in open(os.path.join(HERE, "h1_convergence_output.txt")):
        m = re.match(r"alpha=([\d.]+): 1M .*Delta1 =\s*([\d.]+)", line)
        if m: conv[float(m.group(1))] = float(m.group(2))
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.2, 3.0), gridspec_kw=dict(wspace=0.38))
    ok = np.isfinite(D1)
    ax1.plot(a1[ok] * 1e3, D1[ok], "-o", color=FOC, ms=3, lw=1.2, label="100k seeds per α")
    ka = sorted(conv)
    ax1.plot([k * 1e3 for k in ka], [conv[k] for k in ka], "D", mfc="white", mec=FOC, ms=4, zorder=3,
             label="1M seeds")
    ax1.axvspan(6.8, 10.2, color=SN, alpha=0.15, lw=0); ax1.axhline(9, color=GREY, lw=0.8, ls="--")
    ax1.text(8.5, 280, "supernova-\npreferred α", color=SN, ha="center", fontsize=7)
    ax1.text(0.3, 10.5, "Δ₁ = 9 (pre-registered)", color=GREY, fontsize=7, ha="left", va="bottom")
    ax1.set_yscale("log"); ax1.set_ylim(5, 3000); ax1.set_xlim(0, 21)
    ax1.set_yticks([10, 100, 1000]); ax1.set_yticklabels(["10", "100", "1k"])
    ax1.set_xlabel("fluctuation amplitude α (×10⁻³)"); ax1.set_ylabel("Δ₁ = −2 ln L̂ − χ²$_{ΛCDM}$  (lower = better)")
    ax1.set_title("Zero-mean Model 1 never matches ΛCDM")
    ax1.legend(loc="upper center", fontsize=7, handlelength=1.4)
    m = a2 <= 0.0061
    ax2.plot(a2[m] * 1e3, lam[m], "-o", color=FOC, ms=3, lw=1.2, label="DESI DR2 data, λ(α)")
    ax2.fill_between(ac * 1e3, lo, hi, color=CAL, alpha=0.15, lw=0)
    ax2.plot(ac * 1e3, t95, "s-", color=CAL, ms=3, lw=1, label="calibrated 95 % threshold (mocks)")
    for t, lab in ((3.84, "3.84"), (2.71, "2.71")):
        ax2.axhline(t, color=GREY, lw=0.8, ls="--")
        ax2.text(6.25, t, f"asymptotic {lab}", color=GREY, fontsize=7, ha="right", va="bottom")
    ax2.axvline(a95 * 1e3, color=CAL, lw=0.8, ls=":")
    ax2.axvspan(5.1, 6.3, color=SN, alpha=0.15, lw=0)
    ax2.text(5.7, 6.0, "supernova-\npreferred α\n(≥ 2σ lower\nedge)", color=SN, ha="center", fontsize=7)
    ax2.text(a95 * 1e3 + 0.1, 0.4, f"α₉₅ = {a95 * 1e3:.1f}×10⁻³", color=CAL, fontsize=7, ha="left", va="bottom")
    ax2.set_xlim(0, 6.3); ax2.set_ylim(0, 1.08 * lam[m].max())
    ax2.set_xlabel("fluctuation amplitude α (×10⁻³)"); ax2.set_ylabel("λ(α) = −2 ln[L$_p$(α)/L$_p$(0)]")
    ax2.set_title(f"Calibrated limit: α < {a95 * 1e3:.1f}×10⁻³ (95 %)")
    ax2.legend(loc="upper left", fontsize=7, handlelength=1.4)
    for ax, L in ((ax1, "a"), (ax2, "b")):
        ax.text(-0.17, 1.04, L, transform=ax.transAxes, fontweight="bold", fontsize=10)
    return fig


if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "..", "figures", "everpresent_lambda_desi.png")
    f = make(); f.savefig(out); print("saved", out)
