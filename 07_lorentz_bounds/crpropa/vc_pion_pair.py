"""Emission rates N -> N pi and N -> N e+ e- for the lattice dispersion E = p + m^2/2p - (xi/2) S p^3 (10 Dec 2026).

Same level of approximation as 15_vc_rate.py (collinear limit, tree level, LIV only in the dispersion relations; energies in
units of the N -> N gamma threshold, P = E / E_th(gamma), evaluated at a = l_P; all rates scale as a^{1/2} at fixed P).

Pion emission (y = pion momentum fraction). Energy conservation fixes k_perp^2 = y (1-y) Q_pi with
    Q_pi = m^2 [X D_pi(y) - y/(1-y)] - m_pi^2 / y,   X = xi p^4 / m^2,   D_pi = S_pi y^3 + S_p ((1-y)^3 - 1).
Pseudoscalar vertex g psibar i gamma5 psi pi:  (1/2) sum |u' gamma5 u|^2 = (k_perp^2 + y^2 m^2) / (1-y);
light-cone two-body phase space gives dGamma/dy = <|M|^2> / (16 pi E), hence
    dGamma_pi/dy = 3 (g^2/4pi) (k_perp^2 + y^2 m^2) / (4 E (1-y)) * F^2(|t|),  |t| = xi S_pi y^4 p^4 - m_pi^2,
where 3 = 1 (pi0) + 2 (pi+-, coupling sqrt 2 g); pi0 share 1/3.  g^2/4pi = 13.73 (Arndt et al., VPI/GW pi N dispersion
analysis, nucl-th/9910040). Form factor F (pi NN): axial dipole (1 + |t|/M_A^2)^-2 with M_A = 1.026 GeV (Bernard,
Elouadrhiri & Meissner, J. Phys. G 28 (2002) R1) as nominal; 'pointlike' (F = 1) and 'dipole4' (F^2 -> F^4) as brackets.
Not included: Delta(1232) and multi-pion final states, pion LIV after emission, n/p and pi+/pi0 mass and S differences.

Pair emission (y = momentum fraction of the e+e- pair). Factorised leading-order form (virtual photon of 'mass'
mu^2 = s_ee - s_gamma, light-cone energy denominator mu^2 / 2k):
    dGamma_ee/dy = int dz int dmu^2 (alpha/2pi) [(z^2+(1-z)^2) q^2 + m_e^2] / (z(1-z) mu^4) * dGamma_gamma/dy |_{Q -> Q - mu^2/y}
with q^2 = z(1-z)(mu^2 - xi k^4 Delta_z) - m_e^2 >= 0, Delta_z = S_gamma - S_e (z^3 + (1-z)^3) > 0, k = y p.
mu^2 > 0 always (photons are more subluminal than any e+e- pair), so there is no resonant real-photon pole and the
photon cannot decay. Only the transverse (leading) virtual-photon numerator is kept.
"""
import importlib.util, os
import numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize_scalar

_s = importlib.util.spec_from_file_location("vcrate_pp", os.path.join(os.path.dirname(os.path.abspath(__file__)), "15_vc_rate.py"))
VR = importlib.util.module_from_spec(_s); _s.loader.exec_module(VR)

ALPHA, MP, F0, PTH = VR.ALPHA, VR.MP, VR.F0, VR.PTH_LP
SP, SG, SPI, SE = 0.546e-2, 76.9e-2, 1.14e-2, 71.6e-2
MPI, ME = 134.977e6, 0.51099895e6
G2_4PI = 13.73
MA2 = (1.026e9) ** 2
R2 = (MPI / MP) ** 2

FF = {"nominal": lambda t: (1 + t / MA2) ** -4,          # F^2 for an axial-dipole F
      "pointlike": lambda t: np.ones_like(np.asarray(t, float)),
      "dipole4": lambda t: (1 + t / MA2) ** -8}


def Dpi(y):
    return SPI * y ** 3 + SP * ((1 - y) ** 3 - 1)


def Qpi(y, P):                                            # eV^2
    X = F0 * P ** 4
    return MP ** 2 * (X * Dpi(y) - y / (1 - y)) - MPI ** 2 / y


def dGdy_pi(y, P, ff="nominal"):
    y = np.asarray(y, float); X = F0 * P ** 4; E = P * PTH
    Q = Qpi(y, P); kt2 = y * (1 - y) * Q
    t = np.maximum(MP ** 2 * X * SPI * y ** 4 - MPI ** 2, 0.0)
    out = 3 * G2_4PI * (kt2 + y ** 2 * MP ** 2) / (4 * E * (1 - y)) * FF[ff](t)
    return np.where(Q > 0, out, 0.0)


def threshold_pi():
    """P_thr = min_y [(y/(1-y) + r^2/y) / (F0 D_pi(y))]^(1/4) (D_pi > 0)."""
    f = lambda y: ((y / (1 - y) + R2 / y) / (F0 * Dpi(y))) ** 0.25 if Dpi(y) > 0 else np.inf
    ys = np.linspace(0.3, 0.9999, 200001); v = np.array([f(y) for y in ys[::50]]); y0 = ys[::50][np.argmin(v)]
    r = minimize_scalar(f, bounds=(max(y0 - 0.01, 0.3), min(y0 + 0.01, 0.99999)), method="bounded", options={"xatol": 1e-12})
    return r.fun, r.x


def window_pi(P, n=400001):
    y = np.linspace(1e-6, 1 - 1e-9, n); q = Qpi(y, P) > 0
    if not q.any():
        return None
    i = np.where(q)[0]; return y[max(i[0] - 1, 0)], y[min(i[-1] + 1, n - 1)]


def Gamma_pi(P, ff="nominal"):
    w = window_pi(P)
    if w is None:
        return 0.0, 0.0
    f = lambda y: dGdy_pi(y, P, ff)
    G = quad(f, *w, limit=400)[0]; Gy = quad(lambda y: y * f(y), *w, limit=400)[0]
    return G, Gy


# ------------------------------------------------------------------ pairs
def _dGg_dy_shift(y, P, mu2):
    """N -> N gamma* rate density with Q -> Q - mu^2 / y (15_vc_rate.dGdy with the shifted Q), |t| = xi S_g k^4 - mu^2."""
    X = F0 * P ** 4; E = P * PTH
    Q = MP ** 2 * (X * VR.D(y) - y / (1 - y)) - mu2 / y
    t = np.maximum(MP ** 2 * X * SG * y ** 4 - mu2, 0.0)
    out = ALPHA * ((1 + (1 - y) ** 2) * y * (1 - y) * Q + y ** 4 * MP ** 2) / (2 * E * y ** 2 * (1 - y)) * VR.GD2(t)
    return np.where(Q > 0, out, 0.0)


def dGdy_ee(y, P, nv=161, nmu=64, vmax=22.0):
    """Pair emission density at pair fraction y (scalar y). z through v = ln(z/(1-z)) on [-vmax, vmax] (dz = z(1-z) dv),
    which resolves the very asymmetric splits that open first near threshold; mu^2 log-spaced up to Q y."""
    X = F0 * P ** 4; k4 = MP ** 2 * X * y ** 4           # xi k^4 [eV^2]
    Qg = MP ** 2 * (X * VR.D(y) - y / (1 - y))
    if Qg <= 0:
        return 0.0
    v = np.linspace(-vmax, vmax, nv); z = 1 / (1 + np.exp(-v)); fz = np.zeros(nv)
    for i, zi in enumerate(z):
        u = zi * (1 - zi); Dz = SG - SE * (zi ** 3 + (1 - zi) ** 3)
        m2min = ME ** 2 / u + k4 * Dz; m2max = Qg * y
        if m2max <= m2min:
            continue
        lm = np.linspace(np.log(m2min), np.log(m2max), nmu); m2 = np.exp(lm)
        q2 = u * (m2 - k4 * Dz) - ME ** 2
        split = ALPHA / (2 * np.pi) * ((zi ** 2 + (1 - zi) ** 2) * q2 + ME ** 2) / (u * m2 ** 2)
        fz[i] = u * np.trapezoid(split * _dGg_dy_shift(y, P, m2) * m2, lm)      # u = dz/dv
    return float(np.trapezoid(fz, v))


def threshold_ee():
    """Pair threshold: smallest P with Q_gamma(y) - mu2_min(y)/y > 0 for some (y, z)."""
    def ok(P):
        X = F0 * P ** 4
        for y in np.linspace(0.3, 0.95, 1301):
            Qg = MP ** 2 * (X * VR.D(y) - y / (1 - y))
            if Qg <= 0: continue
            k4 = MP ** 2 * X * y ** 4
            z = 1 / (1 + np.exp(-np.linspace(-22, 22, 4001))); u = z * (1 - z)
            if np.any(Qg * y - (ME ** 2 / u + k4 * (SG - SE * (z ** 3 + (1 - z) ** 3))) > 0):
                return True
        return False
    lo, hi = 1.0, 1.1
    for _ in range(40):
        mid = 0.5 * (lo + hi); lo, hi = (lo, mid) if ok(mid) else (mid, hi)
    return hi
