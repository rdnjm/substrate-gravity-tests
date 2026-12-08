# REVIEW NOTE (added 3 Dec 2026; code below unchanged).
# This script does NOT reproduce the committed ../figures/everpresent_lambda_desi.png. Checked 3 Dec 2026: it plots
# the same data points but omits the annotations (panel letters, seed-count labels, supernova-band labels, threshold
# captions, alpha_95 label, despined axes), its two panel titles overlap, and its pixel size differs (2368x922 vs
# 1911x883). It also hard-codes alpha_95 = 0.00174 and the two 1M-seed points (30.84, 27.32) instead of reading them.
# The original plotting code for the committed figure is not in the repository. make_figure_annotated.py redraws the
# annotated layout from everpresent_results.json and h1_convergence_output.txt (reconstruction, not the original code).
# Running this script overwrites ../figures/everpresent_lambda_desi.png.
"""Figure for 08_everpresent_lambda (reads everpresent_results.json; 1M-seed points from h1_convergence_output.txt)."""
import os, json, numpy as np, matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__))
res = json.load(open(os.path.join(HERE, "everpresent_results.json")))
rows = res["H1"]["rows"]; a1 = np.array([r["alpha"] for r in rows]); D1 = np.array([r["Delta1"] for r in rows])
a2 = np.array(res["H2"]["alpha"]); lam = np.array(res["H2"]["lam"]); a95 = 0.00174
FOC, SN, GREY = "#2b6cb0", "#d97706", "#7f7f7f"
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.0, 2.9), gridspec_kw=dict(wspace=0.38))
ok = np.isfinite(D1)
ax1.plot(a1[ok] * 1e3, D1[ok], "-o", color=FOC, ms=3, lw=1.2); ax1.plot([5, 7], [30.84, 27.32], "D", mfc="white", mec=FOC, ms=4)
ax1.axvspan(6.8, 10.2, color=SN, alpha=0.15, lw=0); ax1.axhline(9, color=GREY, lw=0.8, ls="--")
ax1.set_yscale("log"); ax1.set_ylim(5, 3000); ax1.set_xlim(0, 21)
ax1.set_xlabel("fluctuation amplitude α (×10⁻³)"); ax1.set_ylabel("Δ₁ = −2 ln L̂ − χ²$_{ΛCDM}$")
ax1.set_title("Zero-mean Model 1 never matches ΛCDM", loc="left")
ax2.plot(a2 * 1e3, lam, "-o", color=FOC, ms=3, lw=1.2); ax2.axhline(3.84, color=GREY, lw=0.8, ls="--")
ax2.axvline(a95 * 1e3, color=FOC, lw=0.8, ls=":"); ax2.axvspan(5.1, 12.5, color=SN, alpha=0.15, lw=0)
ax2.set_xlim(-0.4, 12.5); ax2.set_ylim(-1.5, 46)
ax2.set_xlabel("fluctuation amplitude α (×10⁻³)"); ax2.set_ylabel("λ(α) = −2 ln[L$_p$(α)/L$_p$(0)]")
ax2.set_title("With a constant mean, DESI caps α at 1.7×10⁻³", loc="left")
fig.savefig(os.path.join(HERE, "..", "figures", "everpresent_lambda_desi.png"), dpi=300, bbox_inches="tight")
