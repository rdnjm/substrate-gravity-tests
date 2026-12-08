"""Check of Maccione, Taylor, Mattingly & Liberati, JCAP 04 (2009) 022, arXiv:0902.1756 (added 4 Dec 2026).

The README's nearest-neighbour row quotes their dimension-6 bound in the corner eta_p ~ eta_pi < 0 ("must only be below
1e-3"), which this repository's threshold calculation (uhecr_longrange_bounds.py) could not reproduce. Their setup:
E^2 = p^2 + m^2 + eta p^4 / M_Pl^2 for protons and pions (Eq. 5), pure protons, sources (1+z)^3 for z < 1,
injection E^-2 up to E_c = 1e21 eV (Eqs. 19-20), photo-pion threshold from Eq. 12, and pion vacuum Cherenkov (VC)
emission p -> p + pi with threshold Eq. 18:
    p_piVC / (M_Pl m_p)^(1/2) = min_y [ (1/(1-y) + m_pi^2/(m_p^2 y^2)) / (eta_p (y^2 - 3y + 3) - eta_pi y^2 (2y + 1)) ]^(1/4)
Collinear energy conservation for p(p) -> p((1-y)p) + pi(yp) with the same dispersion relations gives instead the
denominator eta_p (y^2 - 3y + 3) - eta_pi y^2 (derived in the docstring of check_vc_exact below).
This script
  (1) tests, with exact (unexpanded) kinematics at 60-digit precision, whether p -> p + pi is allowed for
      eta_p = eta_pi < 0, as Eq. 18 as printed implies and the derived form forbids;
  (2) evaluates Eq. 18 as printed and in the derived form, for the corner eta_p = eta_pi = -1e-3 and nearby values;
  (3) evaluates the photo-pion switch-off energy from Eq. 12 (CMB photons up to a given energy) in the same corner,
      for several photon-energy cutoffs, with the fraction of CMB photons above each cutoff;
  (4) maps the correct (derived) pion VC threshold just off the diagonal, eta_pi = eta_p (1 + d), since their corner is
      "nearly equal", not equal.
Revised 4 Dec 2026 after a re-check: the expansion check now bisects the exact threshold (it previously printed only
the expanded value), and (3)-(4) were added; see uhecr_longrange_note.md section 5 for what they change.
"""
import numpy as np
import mpmath as mp

mp.mp.dps = 60
M_PL = 1.220890e28          # eV (Planck mass, as in their Eq. 5)
M_P, M_PI = 0.938272e9, 0.139570e9


def energy(p, m, eta):
    return mp.sqrt(p ** 2 + m ** 2 + eta * p ** 4 / M_PL ** 2)


def check_vc_exact(p, eta_p, eta_pi, ny=2000):
    """max over y of E_p(p) - E_p((1-y)p) - E_pi(yp) for collinear emission, exact dispersion.
    Expanding E = p + (m^2 + eta p^4/M^2)/(2p) gives the condition
    p^4/(M^2 m_p^2) [eta_p (1-(1-y)^3)/y - eta_pi y^2] >= 1/(1-y) + m_pi^2/(m_p^2 y^2),  (1-(1-y)^3)/y = y^2-3y+3."""
    p = mp.mpf(p); best = -mp.inf
    for y in np.linspace(1e-4, 1 - 1e-4, ny):
        y = mp.mpf(float(y))
        d = energy(p, M_P, eta_p) - energy((1 - y) * p, M_P, eta_p) - energy(y * p, M_PI, eta_pi)
        best = max(best, d)
    return best


def exact_threshold(eta_p, eta_pi, lo=17.0, hi=23.0, ny=600, steps=30):
    """log10 of the lowest momentum (eV) at which exact kinematics allow p -> p + pi (bisection); None if none by 1e23."""
    allowed = lambda lp: check_vc_exact(10 ** lp, eta_p, eta_pi, ny=ny) > 0
    if not allowed(hi):
        return None
    for _ in range(steps):
        mid = 0.5 * (lo + hi)
        lo, hi = (lo, mid) if allowed(mid) else (mid, hi)
    return hi


def frac_above(eps, kT=2.3485e-4):
    """fraction of CMB photons (Planck number spectrum, T = 2.7255 K) with energy above eps (eV)."""
    x0 = mp.mpf(eps) / kT
    return float(mp.quad(lambda x: x ** 2 / (mp.e ** x - 1), [x0, mp.inf]) / (2 * mp.zeta(3)))


def p_vc(eta_p, eta_pi, printed=True):
    """pion VC threshold momentum (eV) from Eq. 18 (printed) or the derived denominator; inf if none."""
    y = np.linspace(1e-4, 1 - 1e-4, 200000)
    num = 1 / (1 - y) + M_PI ** 2 / (M_P ** 2 * y ** 2)
    den = eta_p * (y ** 2 - 3 * y + 3) - eta_pi * y ** 2 * ((2 * y + 1) if printed else 1.0)
    ok = den > 0
    if not ok.any():
        return np.inf
    return np.sqrt(M_PL * M_P) * np.min((num[ok] / den[ok]) ** 0.25)


def p_gzk_off(eta_p, eta_pi, eps_max):
    """highest proton momentum (eV) at which Eq. 12 has a solution for photon energy <= eps_max (eV)."""
    y = np.linspace(1e-4, 1 - 1e-4, 20000)
    ps = np.logspace(18.5, 21.5, 3001)
    on = []
    for p in ps:
        lhs = 4 * p * eps_max * y * (1 - y)
        rhs = M_P ** 2 * y ** 2 + M_PI ** 2 * (1 - y) - p ** 4 / M_PL ** 2 * y * (1 - y) * (eta_p * (1 - (1 - y) ** 3) - eta_pi * y ** 3)
        on.append(np.any(lhs >= rhs))
    on = np.array(on)
    return ps[on].max() if on.any() else np.nan, ps[on].min() if on.any() else np.nan


if __name__ == "__main__":
    print("(1) Exact kinematics, max_y [E_p(p) - E_p((1-y)p) - E_pi(yp)] (> 0 means p -> p + pi is allowed)")
    for eta in (-1e-3, -1e-6):
        for lp in (19.5, 20.0, 20.5, 21.0):
            d = check_vc_exact(10 ** lp, eta, eta)
            print(f"   eta_p = eta_pi = {eta:.0e}, p = 1e{lp}: {mp.nstr(d, 5)} eV  -> {'ALLOWED' if d > 0 else 'forbidden'}")
    for eta_p, eta_pi in ((1e-6, 0.0), (-1e-3, -2e-3)):
        d = check_vc_exact(1e21, eta_p, eta_pi)
        print(f"   control eta_p = {eta_p:.0e}, eta_pi = {eta_pi:.0e}, p = 1e21: {mp.nstr(d, 5)} eV -> {'ALLOWED' if d > 0 else 'forbidden'}")
    for eta_p, eta_pi in ((1e-6, 0.0), (1e-4, 0.0), (-1e-3, -2e-3)):
        print(f"   expansion check eta_p = {eta_p:.0e}, eta_pi = {eta_pi:.0e}: threshold log10 p/eV derived "
              f"{np.log10(p_vc(eta_p, eta_pi, printed=False)):.3f}, exact (bisection) {exact_threshold(eta_p, eta_pi):.3f}")
    print("\n(2) Pion VC threshold from Eq. 18 as printed vs the derived denominator (log10 p / eV)")
    for eta in (-1e-3, -3e-4, -1e-4, -1e-5, -1e-6):
        a, b = p_vc(eta, eta, True), p_vc(eta, eta, False)
        print(f"   eta_p = eta_pi = {eta:.0e}: printed {np.log10(a):.2f}   derived {'none' if np.isinf(b) else f'{np.log10(b):.2f}'}")
    print("   (their text puts the feature at 10^19.85 eV for eta ~ -1e-3; the printed form gives 10^19.51 there)")
    print("\n(3) Photo-pion on CMB photons (Eq. 12): momentum range where a threshold solution exists (log10 p / eV)")
    for eps in (6.3e-4, 2.0e-3, 3.0e-3, 5.0e-3):
        print(f"   [fraction of CMB photons above {eps:.1e} eV: {frac_above(eps):.1e}]")
        for eta in (0.0, -1e-6, -1e-5, -1e-4, -1e-3):
            hi, lo = p_gzk_off(eta, eta, eps)
            print(f"   eps_max = {eps:.1e} eV, eta = {eta:.0e}: on from {np.log10(lo):.2f} to "
                  f"{'>21.5' if hi >= 10 ** 21.49 else f'{np.log10(hi):.2f}'}")
    print("\n(4) Correct pion VC threshold just off the diagonal, eta_p = -1e-3, eta_pi = eta_p (1 + d) (log10 p / eV)")
    for d in (0.0, 0.01, 0.03, 0.1, 0.3, 1.0):
        b = p_vc(-1e-3, -1e-3 * (1 + d), printed=False)
        print(f"   d = {d:<5}: derived {'none' if np.isinf(b) else f'{np.log10(b):.2f}'}")
