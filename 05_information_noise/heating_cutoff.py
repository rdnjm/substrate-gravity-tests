# REVIEW NOTE (added 3 Dec 2026; code below unchanged).
# The docstring's 'independent of r_c except through X' means the model-B cutoffs DO depend on r_c, because X(r_c)
# does (X ~ 1/r_c^2 below the grating period). The printed model-B values (122-216 GHz sharp, 16.6-26.1 GHz Lorentzian)
# are r_c = 100 nm values. heating_cutoff_rc_scan.py tabulates both models for r_c = 1 nm ... 1 mm.
"""
How far must per-atom (D2) localisation noise be cut off in frequency to escape the heat budgets, and how do mechanical
force sensors compare with the interferometer?  Reproduces the numbers in README section 4 and the 6 Nov notes, section 10.

Heating needed to be suppressed by X(r_c) = (white-noise heating at today's interferometric ceiling) / (allowed heating),
taken from nonint_checks.x_r1 (D2, local reading).  Two noise models give different suppression factors:

(A) Field correlated over r_c (CSL-like).  Kicks have wavevector k ~ 1/r_c and excite acoustic phonons at w = c_s k.
    Heating weight per k is k^4 exp(-k^2 r_c^2) (3-D measure x kinetic energy x Gaussian kernel), so with x = w_c r_c / c_s
        sharp cutoff:      fraction = int_0^x k^4 e^-k^2 / int_0^inf k^4 e^-k^2  ~ 0.3009 x^5   (x << 1)
        Lorentzian cutoff: fraction ~ (2/3) x^2
    Caveat: for clusters smaller than r_c this model gives a decoherence rate ~ N^2, not the Gamma = Lambda*N whose
    ceilings are used here; the ceilings would have to be redone.
(B) Independent noise on each atom (what Gamma = Lambda*N requires for nm-size clusters).  A random force on one atom of a
    harmonic solid is absorbed according to the local phonon density of states; for white noise this reproduces the
    free-particle heating.  With a Debye spectrum rho(w) = 3 w^2 / w_D^3:
        sharp cutoff:      fraction = (w_c / w_D)^3
        Lorentzian cutoff: fraction ~ 3 (w_c / w_D)^2           (w_c << w_D)
    independent of r_c except through X.

ASSUMED inputs: c_s = 5.2 km/s for model A (the value that reproduces the 6 Nov table; f_c scales linearly with c_s);
Debye temperatures 470 K (iron, Earth benchmark) and 105-165 K (lead-gold, cryogenic benchmark with m_a = 200 u).
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
import nonint_checks as nc
from information_noise_bounds import lambda_int

HBAR, KB, H, U = 1.054571817e-34, 1.380649e-23, 6.62607015e-34, 1.66053907e-27
CS = 5200.0
BENCH = {"Earth heat flow (iron, 56 u)": dict(X=lambda: nc.x_r1("D2", 1.0, 56.0, nc.EARTH_W_PER_KG), thetaD=(470.0, 470.0)),
         "cryogenic bulk (200 u)": dict(X=lambda: nc.x_r1("D2", 1.0, 200.0, nc.CRYO_W_PER_KG), thetaD=(105.0, 165.0))}


def frac_A(x, shape):
    w = lambda k: k ** 4 * np.exp(-k ** 2)
    tot = quad(w, 0, np.inf)[0]
    if shape == "sharp":
        return quad(w, 0, x)[0] / tot
    return quad(lambda k: w(k) / (1 + (k / x) ** 2), 0, np.inf, limit=200)[0] / tot


def fc_model_A(X, rc, shape):
    """largest cutoff frequency (Hz) with heating suppressed by 1/X (exact integral, not the small-x form)."""
    x = brentq(lambda x: frac_A(x, shape) - 1 / X, 1e-6, 50)
    return x * CS / (2 * np.pi * rc)


def fc_model_B(X, thetaD, shape):
    fD = KB * thetaD / H
    return fD * X ** (-1 / 3) if shape == "sharp" else fD / np.sqrt(3 * X)


def sensors(rc):
    cap = float(lambda_int("D2", rc))
    cant = 2.07e-36 * rc ** 2 / (HBAR ** 2 * 1.07e16)              # Vinante et al. 2020: S_F bound, atom count
    paul = 4 * 20 * U * 2 * np.pi * 80e-9 * KB * 300 * rc ** 2 / HBAR ** 2   # S_F/N = 4 m_a gamma k T, all noise as signal
    return cap, cant, paul


if __name__ == "__main__":
    import csv
    for x in (0.05, 0.1):
        print(f"check model A, x = {x}: sharp {frac_A(x,'sharp'):.3e} (0.3009 x^5 = {0.3009*x**5:.3e}); "
              f"Lorentzian {frac_A(x,'lor'):.3e} ((2/3) x^2 = {2/3*x**2:.3e})")
    rows = []
    i100 = int(np.argmin(abs(nc.RC - 1e-7)))
    print("\nAllowed cutoff for local per-atom (D2) noise at r_c = 100 nm:")
    for name, b in BENCH.items():
        X = float(b["X"]()[i100])
        fa_s, fa_l = fc_model_A(X, 1e-7, "sharp"), fc_model_A(X, 1e-7, "lor")
        fb_s = [fc_model_B(X, t, "sharp") for t in b["thetaD"]]; fb_l = [fc_model_B(X, t, "lor") for t in b["thetaD"]]
        print(f"  {name:30s} X = {X:8.3g}   A (correlated): sharp < {fa_s/1e9:.2f} GHz, Lorentzian < {fa_l/1e6:.0f} MHz"
              f"   B (independent): sharp < {min(fb_s)/1e9:.0f}-{max(fb_s)/1e9:.0f} GHz, Lorentzian < "
              f"{min(fb_l)/1e9:.1f}-{max(fb_l)/1e9:.1f} GHz")
        rows.append(dict(benchmark=name, r_c_m=1e-7, X=X, A_sharp_Hz=fa_s, A_lorentz_Hz=fa_l,
                         B_sharp_Hz_min=min(fb_s), B_sharp_Hz_max=max(fb_s), B_lorentz_Hz_min=min(fb_l),
                         B_lorentz_Hz_max=max(fb_l)))
    print("\nWhole-body per-atom noise: cap per atom (1/s), interferometer vs force sensors (all residual noise as signal):")
    for rc in (1e-8, 1e-7):
        cap, cant, paul = sensors(rc)
        print(f"  r_c = {rc*1e9:3.0f} nm: interferometer {cap:.2e}; cantilever {cant:.3g} ({cant/cap:.0f}x weaker); "
              f"Paul trap {paul:.3g} ({paul/cap:.0f}x weaker)")
    print("  (a clamped cantilever is part of a larger bound body under the whole-body rule; only isolated objects count)")
    with open("heating_cutoff.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    print("saved heating_cutoff.csv")
