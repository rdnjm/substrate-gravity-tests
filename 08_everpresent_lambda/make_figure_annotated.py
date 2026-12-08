"""Reconstruction of the committed figures/everpresent_lambda_desi.png (added 3 Dec 2026; review finding 15 of the
Lorentz/Lambda slice). The committed figure was not produced by make_figure.py: that script omits the annotations
(panel letters, seed-count labels, supernova-band labels, threshold captions, alpha_95 label, despined axes) and
hard-codes alpha_95 = 0.00174 and the two 1M-seed points. This script reads every plotted number from
everpresent_results.json and h1_convergence_output.txt and redraws the annotated layout. It is a reconstruction from
the committed image, not the original plotting code (which is not in the repository); fonts and pixel dimensions
differ. By default it writes everpresent_lambda_desi_reconstructed.png next to this script (set FIG_OUT to override),
so the committed figure is not overwritten.
"""
import os, re, json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
res = json.load(open(os.path.join(HERE, "everpresent_results.json")))
rows = res["H1"]["rows"]; a1 = np.array([r["alpha"] for r in rows]); D1 = np.array([r["Delta1"] for r in rows])
a2 = np.array(res["H2"]["alpha"]); lam = np.array(res["H2"]["lam"]); a95 = res["H2"]["alpha95"]
conv = {}
for line in open(os.path.join(HERE, "h1_convergence_output.txt")):
    m = re.match(r"alpha=([\d.]+): 1M .*Delta1 =\s*([\d.]+)", line)
    if m: conv[float(m.group(1))] = float(m.group(2))
FOC, SN, GREY = "#2b6cb0", "#d97706", "#7f7f7f"
plt.rcParams.update({"font.size": 7, "axes.titlesize": 8, "axes.labelsize": 8})
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(6.4, 2.9), gridspec_kw=dict(wspace=0.42))
ok = np.isfinite(D1)
ax1.plot(a1[ok] * 1e3, D1[ok], "-o", color=FOC, ms=3, lw=1.2)
ka = sorted(conv); ax1.plot([k * 1e3 for k in ka], [conv[k] for k in ka], "D", mfc="white", mec=FOC, ms=4, zorder=3)
ax1.axvspan(6.8, 10.2, color=SN, alpha=0.15, lw=0); ax1.axhline(9, color=GREY, lw=0.8, ls="--")
ax1.text(8.5, 1500, "supernova-\npreferred α", color=SN, ha="center", fontsize=6.5)
ax1.text(2.7, 250, "100k seeds per α", color=FOC, fontsize=6.5)
ax1.text(7.5, 18, "1M seeds (open)", color=FOC, fontsize=6.5)
ax1.text(6.9, 11, "Δ₁ = 9 (strongly disfavoured above)", color=GREY, fontsize=6.5)
ax1.text(0.5, 6, "↓ lower = better fit", color=GREY, fontsize=6.5)
ax1.set_yscale("log"); ax1.set_ylim(5, 3000); ax1.set_xlim(0, 21)
ax1.set_yticks([10, 100, 1000]); ax1.set_yticklabels(["10", "100", "1k"])
ax1.set_xlabel("fluctuation amplitude α (×10⁻³)"); ax1.set_ylabel("Δ₁ = −2 ln L̂ − χ²$_{ΛCDM}$")
ax1.set_title("Zero-mean Model 1 never matches ΛCDM", loc="left")
ax2.plot(a2 * 1e3, lam, "-o", color=FOC, ms=3, lw=1.2); ax2.axhline(3.84, color=GREY, lw=0.8, ls="--")
ax2.axvline(a95 * 1e3, color=FOC, lw=0.8, ls=":"); ax2.axvspan(5.1, 12.5, color=SN, alpha=0.15, lw=0)
ax2.text(a95 * 1e3 + 0.3, 30, f"α₉₅ = {a95*1e3:.1f}×10⁻³", color=FOC, fontsize=7.5)
ax2.text(8.8, 41, "supernova-preferred α\n(above 2σ lower edge)", color=SN, ha="center", fontsize=6.5)
ax2.text(12.2, 5.0, "95 % limit (λ = 3.84)", color=GREY, ha="right", fontsize=6.5)
ax2.text(12.4, 0.0, "↓ lower = better fit", color=GREY, ha="right", fontsize=6.5)
ax2.set_xlim(-0.4, 12.5); ax2.set_ylim(-1.5, 46)
ax2.set_xlabel("fluctuation amplitude α (×10⁻³)"); ax2.set_ylabel("λ(α) = −2 ln[L$_p$(α)/L$_p$(0)]")
ax2.set_title(f"With a constant mean, DESI caps α at {a95*1e3:.1f}×10⁻³", loc="left")
for ax, L in ((ax1, "a"), (ax2, "b")):
    ax.spines[["top", "right"]].set_visible(False)
    ax.text(-0.17, 1.04, L, transform=ax.transAxes, fontweight="bold", fontsize=10)
out = os.environ.get("FIG_OUT", os.path.join(HERE, "everpresent_lambda_desi_reconstructed.png"))
fig.savefig(out, dpi=300, bbox_inches="tight"); print("saved", os.path.basename(out))
