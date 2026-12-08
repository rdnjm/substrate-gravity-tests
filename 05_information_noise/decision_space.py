# REVIEW NOTE (added 3 Dec 2026; code below unchanged).
# The docstring calls Earth's heat flow the strictest benchmark. That holds for correlated (model A) noise. For
# independent per-atom (model B) noise the cryogenic benchmark is stricter (r_c = 100 nm: 122 vs 216 GHz sharp,
# 16.6 vs 18.5 GHz Lorentzian; heating_cutoff_output.txt), so panel a's red curves (Earth) overstate the allowed
# model-B cutoff by up to ~1.8x. frac_B here uses the exact Lorentzian-Debye integral; heating_cutoff.fc_model_B uses
# the small-r form (18.5 vs 18.47 GHz, negligible).
"""
What would the surviving information-noise variant have to commit to, and where could it still be?  (decision memo input)

(a) Local reading, per-atom noise (D2) with a frequency cutoff f_c: largest Lambda allowed by heat budgets and the
    interferometer, Lambda_max(f_c) = Lambda_int / max(1, X * fraction(f_c)), at r_c = 100 nm, strictest benchmark
    (Earth heat flow), for the two noise models and two cutoff shapes of heating_cutoff.py.  The interferometer ceiling
    only applies if f_c is well above the interferometer's own band (~1/tau ~ 100 Hz).
(b) Whole-body reading (no heating): today's ceilings per atom, the LISA Pathfinder limit, an ILLUSTRATIVE future
    interferometer (hypothetical numbers, stated below), and reference rates the idea might naturally produce:
      gravity-strength per atom   G m_a^2 / (hbar R)  for sodium, R = atomic radius (0.19 nm) ... nuclear radius (3.6 fm)
      cosmological                H0 = 70 km/s/Mpc
    These references are dimensional estimates, not predictions of any worked-out model.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import nonint_checks as nc
from heating_cutoff import frac_A, CS, KB, H
from information_noise_bounds import lambda_int

G, HBAR, U = 6.674e-11, 1.054571817e-34, 1.66053907e-27
RC = 1e-7
LAM_INT_100 = float(lambda_int("D2", RC))
LAM_INT_SMALL = float(lambda_int("D2", 1e-9))
X_EARTH = float(nc.x_r1("D2", 1.0, 56.0, nc.EARTH_W_PER_KG)[int(np.argmin(abs(nc.RC - RC)))])
FD_IRON = KB * 470.0 / H


def frac_B(fc, shape):
    r = fc / FD_IRON
    if shape == "sharp":
        return np.minimum(r, 1.0) ** 3
    # Lorentzian against a Debye DOS, exact: 3 r^2 (1 - r atan(1/r))
    return 3 * r ** 2 * (1 - r * np.arctan(1 / r))


def lam_max_local(fc, model, shape):
    if model == "A":
        x = 2 * np.pi * RC * fc / CS
        fr = np.array([frac_A(xi, shape) for xi in np.atleast_1d(x)])
    else:
        fr = frac_B(np.atleast_1d(fc), shape)
    return LAM_INT_100 / np.maximum(1.0, X_EARTH * fr)


def references():
    m = 23 * U
    grav = [G * m ** 2 / (HBAR * R) for R in (0.19e-9, 3.6e-15)]
    h0 = 70e3 / 3.0857e22
    # illustrative future interferometer: 1e5 atoms, 0.1 s free evolution, 5 % unexplained visibility loss resolvable
    future = -np.log(1 - 0.05) / (1e5 * 0.1)
    i100 = int(np.argmin(abs(nc.RC - RC)))
    lisa = LAM_INT_100 / float(nc.x_r2_lpf("D2")[i100])           # same r_c = 100 nm as the ceiling
    return dict(grav_lo=grav[0], grav_hi=grav[1], hubble=h0, future=future, lisa=lisa)


if __name__ == "__main__":
    ref = references()
    print(f"Interferometer ceiling per atom: {LAM_INT_SMALL:.2e} /s (r_c << grating period), {LAM_INT_100:.2e} /s at r_c = 100 nm")
    print(f"Earth heat-flow excess factor X at 100 nm (D2): {X_EARTH:.3g}")
    for model in ("A", "B"):
        for shape in ("sharp", "lor"):
            f = np.logspace(6, 13, 2000); L = lam_max_local(f, model, shape)
            edge = f[np.argmax(L < LAM_INT_100 * 0.999)]
            print(f"  local, model {model} ({'correlated' if model=='A' else 'independent'}), {shape:5s}: full ceiling allowed up "
                  f"to f_c ~ {edge:.2e} Hz; Lambda_max at 1 THz = {lam_max_local(np.array([1e12]), model, shape)[0]:.1e} /s")
    print("\nWhole-body reading: LISA Pathfinder excess factor X (ceiling / LISA-allowed), D1 and D2:")
    for rc in (1e-9, 1e-8, 1e-7):
        i = int(np.argmin(abs(nc.RC - rc)))
        print(f"  r_c = {rc*1e9:5.0f} nm: D1 X = {nc.x_r2_lpf('D1')[i]:.3g}, D2 X = {nc.x_r2_lpf('D2')[i]:.3g}"
              "  (X > 1: LISA excludes the interferometric ceiling value)")
    print("\nWhole-body reading, reference rates per atom (1/s), r_c = 100 nm where relevant:")
    for k, v in ref.items():
        print(f"  {k:9s} {v:.1e}")
    print(f"  gap between today's ceiling and gravity-strength rates: {LAM_INT_100/ref['grav_hi']:.0e} - {LAM_INT_100/ref['grav_lo']:.0e}")
    print(f"  gap between illustrative future reach and gravity-strength rates: {ref['future']/ref['grav_hi']:.0e} - {ref['future']/ref['grav_lo']:.0e}")

    fig, ax = plt.subplots(1, 2, figsize=(8.4, 3.1), gridspec_kw=dict(wspace=0.45, width_ratios=[1.5, 1]))
    f = np.logspace(6, 13, 400)
    for model, shape, c, ls, lab in (("A", "sharp", "#1b6ca8", "-", "correlated field, sharp"),
                                     ("A", "lor", "#1b6ca8", "--", "correlated field, Lorentzian"),
                                     ("B", "sharp", "#d1495b", "-", "independent per atom, sharp"),
                                     ("B", "lor", "#d1495b", "--", "independent per atom, Lorentzian")):
        ax[0].loglog(f, lam_max_local(f, model, shape), ls, color=c, lw=1.3, label=lab)
    ax[0].axhline(LAM_INT_100, color="0.5", lw=0.6)
    ax[0].text(1.3e6, LAM_INT_100 * 1.4, "interferometer ceiling (r_c = 100 nm)", fontsize=6, color="0.35")
    ax[0].set_xlabel("noise cutoff frequency f_c (Hz)"); ax[0].set_ylabel("largest allowed Λ per atom (1/s)")
    ax[0].set_title("Local reading: allowed only below a cutoff", loc="left", fontsize=8)
    ax[0].legend(frameon=False, fontsize=6, loc="lower left"); ax[0].set_ylim(1e-9, 3e-2)
    ys = [("interferometer ceiling", LAM_INT_100, "#1b6ca8"), ("LISA Pathfinder (post hoc)", ref["lisa"], "0.4"),
          ("illustrative future interferometer", ref["future"], "#08519c"),
          ("gravity-strength, nuclear radius", ref["grav_hi"], "#e09f3e"),
          ("gravity-strength, atomic radius", ref["grav_lo"], "#e09f3e"), ("Hubble rate", ref["hubble"], "0.6")]
    ax[1].set_yscale("log"); ax[1].set_ylim(1e-19, 10); ax[1].set_xlim(0, 1); ax[1].set_xticks([])
    ax[1].axhspan(LAM_INT_100, 10, color="0.9", zorder=0); ax[1].text(0.62, 0.02, "excluded", fontsize=6, color="0.4")
    nudge = {"gravity-strength, atomic radius": 6.0, "Hubble rate": 0.15}
    for lab, y, c in ys:
        ax[1].hlines(y, 0.03, 0.25, color=c, lw=2)
        ax[1].text(0.29, y * nudge.get(lab, 1.0), lab, fontsize=6, va="center", color=c)
    ax[1].set_ylabel("Λ per atom (1/s)"); ax[1].set_title("Whole-body reading (r_c = 100 nm)", loc="left", fontsize=8)
    for a, L in zip(ax, "ab"):
        a.text(-0.16, 1.06, L, transform=a.transAxes, fontweight="bold", fontsize=10)
    out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "figures", "information_noise_decision_space.png")
    fig.savefig(out, dpi=300, bbox_inches="tight"); print("saved", os.path.normpath(out))
