"""UHECR bound on the long-range substrate model (model B) for 3 < alpha < 4.

Model B (07_lorentz_bounds/longrange_dispersion.py): infinite ring, J_1 = 1, J_r = lam r^-alpha (r >= 2),
    eps(k) = 2 | sum_r J_r (1 - e^{ikr}) |,  light speed v0 = 2 [1 + lam (zeta(alpha-1) - 1)],
    E(p) = (hbar c / a) eps(k) / v0,  k = p a / (hbar c)  ->  E = p c [1 - f(k)].
Small k (derived here from Li_s(e^mu) = Gamma(1-s)(-mu)^(s-1) + sum zeta(s-m) mu^m/m!):
    eps = v0 k - 2 lam C_alpha k^(alpha-1) + O(k^3),  C_alpha = Gamma(1-alpha) sin(pi (alpha-1)/2) > 0,
    f(k) = b k^n,  n = alpha - 2,  b = kappa/(n+1),  kappa_exact = 2 lam (alpha-1) C_alpha / v0
    (group-velocity shift dv/c = -kappa k^n). At alpha = 3, kappa = lam pi / v0 (repo benchmark).
The code uses the exact f(k) (mpmath polylog, tabulated), not only the leading term: near alpha -> 4 the
O(k^2) velocity term competes with k^n.

Kinematics (collinear threshold configuration, ultra-relativistic, first order in f):
    p + gamma -> N + pi with pion momentum fraction y:
    s_LI - m_p^2 = 4 E omega >= m_N^2/(1-y) + m_pi^2/y - m_p^2 + D(E, y),
    D(E, y) = 2 E^2 [ f_p(k) - (1-y) f_N((1-y)k) - y f_pi(y k) ],   k = g E / E_Pl,  a = g l_P.
    (Same structure as eq. 4.4 of Maccione et al. 2009 and eqs. 44-45 of Martinez-Huerta & Perez-Lorenzana 2017.)
  Universal coefficients (case a): f_p = f_N = f_pi = f, so D > 0: the threshold RISES (photopion switched off).
  Parton-composite hadrons (case b): f_h(k) ~ S_h(n) f(k), S_h(n) = sum_partons <x^(n+1)>; brackets from
    Gagnon & Moore 2004 Table II (sum <x^3> = 0.546 % proton, 1.14 % pion at 1e11 GeV):
    S(n) in [S(2), S(2)^(n/2)] (Jensen + x^n >= x^2 on [0,1]).
  Bethe-Heitler pair production: D_BH = 2E^2 [f_p(k) - (1-2y_e) f_p((1-2y_e)k) - 2 y_e f_e(y_e k)], y_e = m_e/m_p.
  Photodisintegration A -> (A-1) + N: D_A = 2E^2 [f_A(k) - (1-1/A) f_{A-1}((1-1/A)k) - f_N(k/A)/A].
    Superposition (f_A(k) = A^... additive nucleons, Auger 2022 eq. 6.1-6.3): D_A = 0 at this order.

Rates: the LI cross section is shifted, sigma_LIV(eps') = sigma(u) with u + D(E, K(u))/(2 m_p) = eps'
(the configuration with nucleon-rest-frame energy u and inelasticity K(u) costs D extra). Variant 'threshold':
shift by the exact threshold change from minimising over y (smaller shift; conservative).
Cross section: SOPHIA (Muecke et al. 2000, astro-ph/9903478) eqs. 11, 13-17, Table 2, App. A, for p-gamma.
Inelasticity: single-pion K = (1 - (m_p^2 - m_pi^2)/s)/2 (Maccione et al. eq. 4.8) up to eps' = 0.5 GeV,
then log-linear to 0.6 at 2 GeV (Atoyan & Dermer 2003 multi-pion value), constant above.
Pair production: Chodorowski, Zdziarski & Sikora 1992 phi(kappa) as implemented in CRPropa3-data
calc_pairproduction.py (coefficients copied from that code; the 1992 paper itself was not retrieved).
Propagation: continuous energy losses, uniform sources, Planck18 cosmology, CMB only (no EBL).
Units: GeV, cm, Mpc as labelled.
"""
import numpy as np
import mpmath as mp

# ------------------------------------------------------------------ constants
HBARC_CM = 1.973269804e-14          # GeV cm
HBARC_M = 1.9733e-16                 # GeV m  (repo value)
EPL = 1.22e19                        # GeV    (repo value)
LP = 1.616e-35                       # m      (repo value)
MP, MPI, ME = 0.938272, 0.13957, 0.51099895e-3   # GeV
KB = 8.617333e-14                    # GeV/K
T0 = 2.7255                          # K
KT0 = KB * T0                        # GeV
RE = 2.8179403e-13                   # cm
ALPHA_FS = 1 / 137.035999
MPC = 3.0856776e24                   # cm
UB = 1e-30                           # cm^2 per microbarn
C_KMS = 299792.458
H0, OM = 67.66, 0.30966              # Planck18 (astropy.cosmology.Planck18)
DH_MPC = C_KMS / H0                  # Hubble distance, Mpc
EV = 1e-9                            # GeV per eV

def hubble_ratio(z):
    return np.sqrt(OM * (1 + z) ** 3 + (1 - OM))

# ------------------------------------------------------------------ model-B dispersion
def v0_of(lam, alpha):
    return 2 * (1 + lam * (mp.zeta(alpha - 1) - 1))

def eps_exact(k, lam, alpha):
    z = mp.e ** (1j * k)
    s = (mp.zeta(alpha) - 1) - (mp.polylog(alpha, z) - z)
    return 2 * abs((1 - z) + lam * s)

def kappa_exact(lam, alpha):
    a = mp.mpf(alpha)
    C = mp.pi / 4 if abs(a - 3) < 1e-12 else mp.gamma(1 - a) * mp.sin(mp.pi * (a - 1) / 2)
    return float(2 * lam * (a - 1) * C / v0_of(lam, a))

class Dispersion:
    """f(k) = 1 - eps(k)/(v0 k) tabulated in log-log; power-law (leading term) continuation below the table."""
    def __init__(self, lam, alpha, lattice=False, kmin=1e-30, kmax=1e-2, npts=57):
        self.lam, self.alpha, self.lattice = lam, alpha, lattice
        if lattice:                                   # nearest-neighbour lattice, f = 1 - sin(k/2)/(k/2)
            self.n, self.kappa = 2.0, 0.125
        else:
            self.n, self.kappa = alpha - 2.0, kappa_exact(lam, alpha)
        self.b = self.kappa / (self.n + 1)
        mp.mp.dps = 80
        lk = np.linspace(np.log10(kmin), np.log10(kmax), npts)
        fv = []
        for e in lk:
            k = mp.mpf(10) ** mp.mpf(e)
            if lattice:
                f = 1 - mp.sin(k / 2) / (k / 2)
            else:
                f = 1 - eps_exact(k, lam, mp.mpf(alpha)) / (v0_of(lam, mp.mpf(alpha)) * k)
            fv.append(float(f))
        fv = np.array(fv)
        assert np.all(fv > 0), "f(k) must be positive (subluminal)"
        self.lk, self.lf = lk, np.log10(fv)
        self.ratio_small = fv[0] / (self.b * 10 ** (lk[0] * self.n))   # leading-term check (should be ~1)

    def f(self, k):
        k = np.asarray(k, float)
        lk = np.log10(np.maximum(k, 1e-300))
        out = 10 ** np.interp(lk, self.lk, self.lf)
        low = lk < self.lk[0]
        out = np.where(low, 10 ** (self.lf[0] + self.n * (lk - self.lk[0])), out)
        return np.where(k > 0, out, 0.0)

# ------------------------------------------------------------------ parton suppression (case b)
GM_S2 = {"p": 0.546e-2, "pi": 1.14e-2, "e": 71.6e-2, "gamma": 76.9e-2}   # Gagnon & Moore 2004, Table II
def S_bracket(species, n):
    """Range of sum_partons <x^(n+1)> for 0 < n <= 2: [S(2), S(2)^(n/2)]; n>2 not needed."""
    s2 = GM_S2[species]
    return s2, s2 ** (n / 2)

# ------------------------------------------------------------------ cross section (SOPHIA, p-gamma, microbarn)
_RES = [  # M, Gamma, sigma0+ (Table 2, p-gamma)
    (1.231, 0.11, 31.125), (1.440, 0.35, 1.389), (1.515, 0.11, 25.567), (1.525, 0.10, 6.948),
    (1.675, 0.16, 2.779), (1.675, 0.15, 0.000), (1.680, 0.125, 17.508), (1.690, 0.29, 11.116),
    (1.895, 0.35, 1.667), (1.950, 0.30, 11.116)]

def _Qf(x, xth, w):
    return np.clip((x - xth) / w, 0.0, 1.0)

def _Pl(x, xth, xmax, a):
    A = a * xmax / xth
    out = np.zeros_like(x)
    m = x > xth
    out[m] = ((x[m] - xth) / (xmax - xth)) ** (A - a) * (x[m] / xmax) ** (-A)
    return out

def sigma_sophia(ep):
    """Total p-gamma cross section [microbarn] vs nucleon-rest-frame photon energy ep [GeV]."""
    ep = np.asarray(ep, float)
    s = MP ** 2 + 2 * MP * ep
    tot = np.zeros_like(ep)
    for i, (M, G, s0) in enumerate(_RES):
        bw = s / ep ** 2 * s0 * G ** 2 * s / ((s - M ** 2) ** 2 + G ** 2 * s)
        tot += bw * (_Qf(ep, 0.152, 0.17) if i == 0 else _Qf(ep, 0.152, 0.38))
    tot += 92.7 * _Pl(ep, 0.152, 0.25, 2) + 40 * np.exp(-(ep - 0.29) ** 2 / 0.002) \
        - 15 * np.exp(-(ep - 0.37) ** 2 / 0.002)
    tot += 37.7 * _Pl(ep, 0.4, 0.6, 2)
    tot += 80.3 * _Qf(ep, 0.51, 0.1) * ep ** -0.34
    frag = np.where(ep > 0.85, (1 - np.exp(-(ep - 0.85) / 0.69)) * (28.8 * ep ** -0.34 + 58.3 * ep ** 0.095), 0)
    tot += 1.15 * frag
    return np.where(ep > 0.152, np.maximum(tot, 0), 0.0)

def sigma_atoyan(ep):
    """Atoyan & Dermer 2003 two-step approximation [microbarn]."""
    ep = np.asarray(ep, float)
    return np.where((ep >= 0.2) & (ep <= 0.5), 340.0, 0.0) + np.where(ep > 0.5, 120.0, 0.0)

def K_inel(ep, model="sophia"):
    ep = np.asarray(ep, float)
    if model == "atoyan":
        return np.where(ep > 0.5, 0.6, 0.2)
    s = MP ** 2 + 2 * MP * ep
    k1 = 0.5 * (1 - (MP ** 2 - MPI ** 2) / s)
    k05 = 0.5 * (1 - (MP ** 2 - MPI ** 2) / (MP ** 2 + 2 * MP * 0.5))
    t = np.clip(np.log(np.maximum(ep, 1e-9) / 0.5) / np.log(4.0), 0, 1)
    return np.where(ep <= 0.5, k1, k05 + (0.6 - k05) * t)

# ------------------------------------------------------------------ LIV threshold terms
class Species:
    """Effective f for proton, nucleon, pion, electron: f_i(k) = S_i * f(k)."""
    def __init__(self, disp, case="universal", S=None):
        self.d = disp
        self.case = case
        if case == "universal":
            self.S = {"p": 1.0, "pi": 1.0, "e": 1.0}
        else:
            self.S = S
    def f(self, sp, k):
        return self.S[sp] * self.d.f(k)

def D_photopion(E, y, sp, g):
    """Extra s needed [GeV^2] for p gamma -> N pi with pion momentum fraction y. E in GeV."""
    k = g * E / EPL
    return 2 * E ** 2 * (sp.f("p", k) - (1 - y) * sp.f("p", (1 - y) * k) - y * sp.f("pi", y * k))

def D_pair(E, sp, g):
    ye = ME / MP
    k = g * E / EPL
    return 2 * E ** 2 * (sp.f("p", k) - (1 - 2 * ye) * sp.f("p", (1 - 2 * ye) * k) - 2 * ye * sp.f("e", ye * k))

def threshold_eps(E, sp, g, ny=4000):
    """Exact (collinear, first-order) photopion threshold in nucleon-rest-frame photon energy [GeV] vs E."""
    y = np.linspace(1e-4, 1 - 1e-4, ny)[None, :]
    E2 = np.atleast_1d(E)[:, None]
    F = MP ** 2 / (1 - y) + MPI ** 2 / y - MP ** 2 + D_photopion(E2, y, sp, g)
    return F.min(axis=1) / (2 * MP)

# ------------------------------------------------------------------ energy-loss rates on the CMB
U = np.logspace(np.log10(0.1521), 4, 900)          # nucleon-rest-frame photon energy grid [GeV]

def pion_rates(E, T, sp=None, g=0.0, xs="sophia", scheme="K"):
    """Return (1/E dE/dx, 1/lambda_int) [1/Mpc] for protons of energy E [GeV] on a blackbody at T [K]."""
    E = np.atleast_1d(E).astype(float)
    kT = KB * T
    gam = E / MP
    sig = (sigma_sophia(U) if xs == "sophia" else sigma_atoyan(U)) * UB
    K = K_inel(U, xs)
    if sp is None or g == 0:
        Dl = np.zeros((E.size, U.size))
    elif scheme == "K":
        Dl = D_photopion(E[:, None], K[None, :], sp, g) / (2 * MP)
    else:  # threshold scheme: uniform shift = exact threshold change
        Dl = (threshold_eps(E, sp, g) - threshold_eps(E, sp, 0.0))[:, None] * np.ones((1, U.size))
    ep = U[None, :] + Dl
    jac = np.gradient(ep, U, axis=1)
    x = ep / (2 * gam[:, None] * kT)
    W = -np.log(-np.expm1(-np.minimum(x, 700)))
    pref = kT / (2 * gam ** 2 * np.pi ** 2 * HBARC_CM ** 3)
    base = jac * ep * sig[None, :] * W
    loss = pref * np.trapezoid(base * K[None, :], U, axis=1) * MPC
    rint = pref * np.trapezoid(base, U, axis=1) * MPC
    return loss, rint

_C92c = np.array([0.8048, 0.1459, 1.137e-3, -3.879e-6])
_C92d = np.array([-86.07, 50.96, -14.45, 8 / 3.])
_C92f = np.array([2.910, 78.35, 1837])
def phi_c92(k):
    k = np.asarray(k, float)
    out = np.zeros_like(k)
    lo = (k > 2) & (k < 25)
    x = k[lo] - 2
    out[lo] = np.pi / 12 * x ** 4 / (1 + sum(_C92c[i] * x ** (i + 1) for i in range(4)))
    hi = k >= 25
    lk = np.log(k[hi])
    out[hi] = k[hi] * sum(_C92d[i] * lk ** i for i in range(4)) / (1 - sum(_C92f[i] * k[hi] ** -(i + 1) for i in range(3)))
    return out

KAP = np.logspace(np.log10(2.0001), 9, 700)
def pair_loss(E, T, sp=None, g=0.0):
    """Bethe-Heitler 1/E dE/dx [1/Mpc] (C92 eq. 3.11 via CRPropa3-data), LIV as shift of kappa."""
    E = np.atleast_1d(E).astype(float)
    kT = KB * T
    gam = E / MP
    dk = np.zeros(E.size) if (sp is None or g == 0) else D_pair(E, sp, g) / (2 * MP * ME)
    eps = KAP[None, :] * ME / (2 * gam[:, None])
    n = eps ** 2 / (np.pi ** 2 * HBARC_CM ** 3 * np.expm1(np.minimum(eps / kT, 700)))
    ph = phi_c92(KAP[None, :] - dk[:, None])
    integ = ME * n * ph / KAP[None, :] ** 2
    return ALPHA_FS * RE ** 2 * (ME / MP) / gam * np.trapezoid(integ, KAP, axis=1) * MPC

# ------------------------------------------------------------------ propagation (continuous energy losses)
LE_TAB = np.arange(17.0, 23.51, 0.025)            # log10(E/eV) table
Z_TAB = np.linspace(0, 3.0, 31)

def loss_table(sp=None, g=0.0, xs="sophia", scheme="K", pair=True):
    """1/E dE/dx [1/Mpc] on (Z_TAB, LE_TAB): photopion (+ pair). LIV shift computed once (z-independent)."""
    E = 10 ** LE_TAB * EV
    gam = E / MP
    sig = (sigma_sophia(U) if xs == "sophia" else sigma_atoyan(U)) * UB
    K = K_inel(U, xs)
    if sp is None or g == 0:
        Dl = np.zeros((E.size, U.size))
    elif scheme == "K":
        Dl = D_photopion(E[:, None], K[None, :], sp, g) / (2 * MP)
    else:
        Dl = (threshold_eps(E, sp, g) - threshold_eps(E, sp, 0.0))[:, None] * np.ones((1, U.size))
    ep = U[None, :] + Dl
    jac = np.gradient(ep, U, axis=1)
    base = jac * ep * sig[None, :] * K[None, :]
    dk = np.zeros(E.size) if (sp is None or g == 0) else D_pair(E, sp, g) / (2 * MP * ME)
    ph = phi_c92(KAP[None, :] - dk[:, None]) / KAP[None, :] ** 2
    tab = np.zeros((Z_TAB.size, E.size))
    for i, z in enumerate(Z_TAB):
        kT = KB * T0 * (1 + z)
        x = ep / (2 * gam[:, None] * kT)
        W = -np.log(-np.expm1(-np.minimum(x, 700)))
        pref = kT / (2 * gam ** 2 * np.pi ** 2 * HBARC_CM ** 3)
        tab[i] = pref * np.trapezoid(base * W, U, axis=1) * MPC
        if pair:
            eps = KAP[None, :] * ME / (2 * gam[:, None])
            n = eps ** 2 / (np.pi ** 2 * HBARC_CM ** 3 * np.expm1(np.minimum(eps / kT, 700)))
            tab[i] += ALPHA_FS * RE ** 2 * (ME / MP) / gam * np.trapezoid(ME * n * ph, KAP, axis=1) * MPC
    return tab

LE_OBS = np.arange(17.8, 21.51, 0.02)

def trajectories(tab, zmax=3.0, dz=5e-4):
    """Backward CEL integration; returns z grid, lnEg[z, E_obs] and dlnEg/dlnE."""
    nz = int(round(zmax / dz))
    zs = np.linspace(0, zmax, nz + 1)
    lnE0 = np.log(10 ** LE_OBS)
    ltab = np.log(np.maximum(tab, 1e-30))
    lnEtab = np.log(10 ** LE_TAB)
    def rhs(z, lnE):
        iz = min(int(z / (Z_TAB[1] - Z_TAB[0])), Z_TAB.size - 2)
        w = (z - Z_TAB[iz]) / (Z_TAB[1] - Z_TAB[0])
        b = np.exp((1 - w) * np.interp(lnE, lnEtab, ltab[iz]) + w * np.interp(lnE, lnEtab, ltab[iz + 1]))
        return 1 / (1 + z) + DH_MPC * b / ((1 + z) * hubble_ratio(z))
    lnE = np.empty((zs.size, lnE0.size)); lnE[0] = lnE0
    cap = lnEtab[-1]
    for j in range(nz):
        z, y = zs[j], lnE[j]
        k1 = rhs(z, y); k2 = rhs(z + dz / 2, y + dz / 2 * k1)
        k3 = rhs(z + dz / 2, y + dz / 2 * k2); k4 = rhs(z + dz, y + dz * k3)
        lnE[j + 1] = np.minimum(y + dz / 6 * (k1 + 2 * k2 + 2 * k3 + k4), cap + 1)
    dlog = np.gradient(lnE, lnE0, axis=1)
    return zs, lnE, dlog

def spectrum(zs, lnE, dlog, gamma_g=2.4, lecut=21.5, m=0.0):
    """Differential flux J(E_obs) (arbitrary normalisation)."""
    Eg = np.exp(lnE) / 1e18                       # in EeV for numerical range
    Q = Eg ** (-gamma_g) * np.exp(-Eg / 10 ** (lecut - 18))
    Q = np.where(lnE > np.log(10 ** LE_TAB[-1]), 0.0, Q)
    E0 = (10 ** LE_OBS) / 1e18
    integrand = (1 + zs[:, None]) ** m / ((1 + zs[:, None]) * hubble_ratio(zs)[:, None]) * Q * dlog * np.exp(lnE) / 1e18 / E0[None, :]
    return np.trapezoid(integrand, zs, axis=0)

def integral(le, J):
    E = 10 ** le
    # cumulative from the top, log-trapezoid
    seg = 0.5 * (J[1:] * E[1:] + J[:-1] * E[:-1]) * np.diff(np.log(E))
    cum = np.concatenate([np.cumsum(seg[::-1])[::-1], [0.0]])
    return cum

def E_half(le, J, fit=(18.0, 19.477)):
    """Berezinsky et al. 2006 E_1/2: integral flux falls to 1/2 of power-law fit on 1e18-3e19 eV."""
    I = integral(le, J)
    m = (le >= fit[0]) & (le <= fit[1]) & (I > 0)
    c = np.polyfit(le[m], np.log10(I[m]), 1)
    r = np.log10(np.maximum(I, 1e-300)) - np.polyval(c, le)
    sel = (le > fit[1]) & np.isfinite(r)
    idx = np.where(sel & (r < np.log10(0.5)))[0]
    if idx.size == 0:
        return np.inf
    i = idx[0]
    return np.interp(np.log10(0.5), [r[i], r[i - 1]], [le[i], le[i - 1]])

# ------------------------------------------------------------------ data
AUGER_LE = np.array([18.45, 18.55, 18.65, 18.75, 18.85, 18.95, 19.05, 19.15, 19.25, 19.35, 19.45, 19.55, 19.65,
                     19.75, 19.85, 19.95, 20.05, 20.15])
AUGER_N = np.array([83143, 47500, 28657, 17843, 12435, 8715, 6050, 4111, 2620, 1691, 991, 624, 372, 156, 83, 24, 9, 6])
AUGER_J = np.array([1.9383e-18, 9.076e-19, 4.310e-19, 2.164e-19, 1.227e-19, 6.852e-20, 3.796e-20, 2.055e-20,
                    1.035e-20, 0.533e-20, 2.492e-21, 1.252e-21, 5.98e-22, 1.93e-22, 8.10e-23, 1.86e-23, 5.5e-24, 2.9e-24])
# km^-2 yr^-1 sr^-1 eV^-1 (Auger PRD 102, 062005 (2020) Table VI); bins 20.25, 20.35: 0 events
AUGER_EXPOSURE = 60400.0      # km^2 sr yr (same paper, Sec. VII)
AUGER_E34 = (46e18, 3e18, 6e18)   # suppression energy, stat, sys (Table III)
AUGER_ESCALE = 0.14
TA_EHALF_LOG = (19.79, 0.04)  # TA SD E_1/2 (ICRC2019, PoS(ICRC2019)298)
TA_ESCALE = 0.21
TA_ECUT_LOG = (19.83, 0.03)   # TA 16-yr SD cutoff (arXiv:2510.02740)

def auger_ehalf(N=AUGER_N, fit=(18.4, 19.5)):
    """E_1/2 (Berezinsky definition) computed here from Auger Table VI; integral above lower bin edges."""
    J = AUGER_J * N / AUGER_N
    lo, hi = 10 ** (AUGER_LE - 0.05), 10 ** (AUGER_LE + 0.05)
    I = np.cumsum((J * (hi - lo))[::-1])[::-1]
    le = AUGER_LE - 0.05
    m = (le >= fit[0]) & (le <= fit[1])
    c = np.polyfit(le[m], np.log10(I[m]), 1)
    r = np.log10(np.maximum(I, 1e-300)) - np.polyval(c, le)
    i = np.where((le > fit[1]) & (r < np.log10(0.5)))[0][0]
    return float(np.interp(np.log10(0.5), [r[i], r[i - 1]], [le[i], le[i - 1]]))

# Auger bins used in the high-energy likelihood (reference bin 19.65 excluded); 20.25, 20.35 have 0 events
LIK_LE = np.array([19.75, 19.85, 19.95, 20.05, 20.15, 20.25, 20.35])
LIK_N = np.array([152, 80, 23, 9, 6, 0, 0])
REF_LE, REF_N = 19.65, 373

def bin_counts(J):
    """Model counts per 0.1-dex bin centred on LIK_LE, normalised to the reference bin."""
    E = 10 ** LE_OBS
    def binint(c):
        m = (LE_OBS >= c - 0.05 - 1e-9) & (LE_OBS <= c + 0.05 + 1e-9)
        return np.trapezoid(J[m] * E[m], np.log(E[m]))
    ref = binint(REF_LE)
    return np.array([binint(c) for c in LIK_LE]) / ref

def criteria(J, J0, src=None):
    """Test statistics for a LIV spectrum J against the LI spectrum J0 (same source model).
    dlogEh: shift of E_1/2; TS_fp: -2 Delta lnL of Auger bins >= 10^19.7 for the LIV-induced proton excess,
    with proton fraction fp in the 10^19.65 bin."""
    out = {"logEh": E_half(LE_OBS, J), "logEh0": E_half(LE_OBS, J0)}
    out["dlogEh"] = out["logEh"] - out["logEh0"]
    r, r0 = bin_counts(J), bin_counts(J0)
    for fp in (1.0, 0.1, 0.01):
        exc = np.clip(fp * REF_N * (r - r0), 0, None)
        ts = np.where(LIK_N > 0, 2 * (exc - LIK_N * np.log1p(exc / np.maximum(LIK_N, 1))), 2 * exc)
        out[f"TS_{fp}"] = float(ts.sum())
        out[f"Nexc_{fp}"] = float(exc.sum())
    return out

SOURCES = {"main": dict(gamma_g=2.4, lecut=21.5, m=0.0), "g2.1": dict(gamma_g=2.1, lecut=21.5, m=0.0),
           "g2.7": dict(gamma_g=2.7, lecut=21.5, m=0.0), "m3": dict(gamma_g=2.4, lecut=21.5, m=3.0),
           "cut21": dict(gamma_g=2.4, lecut=21.0, m=0.0), "cut20.5": dict(gamma_g=2.4, lecut=20.5, m=0.0)}

_LI_CACHE = {}
def li_traj(xs="sophia"):
    if xs not in _LI_CACHE:
        _LI_CACHE[xs] = trajectories(loss_table(xs=xs))
    return _LI_CACHE[xs]

def run_point(sp, g, scheme="K", xs="sophia"):
    zs, lnE, dl = trajectories(loss_table(sp, g, xs=xs, scheme=scheme))
    z0, l0, d0 = li_traj(xs)
    res = {}
    for name, kw in SOURCES.items():
        res[name] = criteria(spectrum(zs, lnE, dl, **kw), spectrum(z0, l0, d0, **kw))
    return res

def g_centre(disp, Sp=1.0, le=20.3, shift=0.3):
    """Analytic estimate: grain for which the Delta-region shift D/(2 m_p) reaches `shift` GeV at 10^le eV."""
    E = 10 ** le * EV
    n = disp.n
    Phi = 1 - 0.8 ** (n + 1) - 0.2 ** (n + 1)
    kn = shift * MP / (E ** 2 * disp.b * Sp * Phi)
    return EPL / E * kn ** (1 / n)

def crossing(lg, ts, thr):
    """Smallest log g at which ts >= thr (log-linear interpolation); nan if never; -inf if already at grid start."""
    ts = np.asarray(ts, float)
    above = np.where(ts >= thr)[0]
    if above.size == 0:
        return np.nan
    i = above[0]
    if i == 0:
        return -np.inf
    return float(np.interp(thr, [ts[i - 1], ts[i]], [lg[i - 1], lg[i]]))


# ================================================================== scan driver
def run_scan(outfile='scan_results.json'):
    """Grid scan in grain size for every (alpha, lambda, case). ~1 h on 8 threads."""
    import json, time
    from concurrent.futures import ThreadPoolExecutor
    global jobs


    ALPHAS = [round(3.0 + 0.05 * i, 2) for i in range(20)]
    LAMS = [0.25, 0.5]
    NG = 16

    def make_species(disp, case):
        n = disp.n
        if case == "universal":
            return Species(disp, "universal"), 1.0
        lo = case == "parton_low"
        Sp = S_bracket("p", n)[0 if lo else 1]
        Spi = S_bracket("pi", n)[0 if lo else 1]
        return Species(disp, "parton", {"p": Sp, "pi": Spi, "e": 1.0}), Sp

    jobs = []
    for a in ALPHAS:
        for lam in LAMS:
            for case in ("universal", "parton_low", "parton_high"):
                jobs.append((a, lam, case, "K", "sophia", False))
    for a in (3.0, 3.25, 3.5, 3.75, 3.95):
        jobs.append((a, 0.5, "universal", "thr", "sophia", False))
        jobs.append((a, 0.5, "universal", "K", "atoyan", False))
    for case in ("universal", "parton_low", "parton_high"):      # nearest-neighbour lattice cross-check (n = 2)
        jobs.append((4.0, 0.0, case, "K", "sophia", True))
    jobs.append((4.0, 0.0, "universal", "thr", "sophia", True))

    li_traj("sophia"); li_traj("atoyan")
    DISP = {}
    def get_disp(a, lam, lattice):
        key = (a, lam, lattice)
        if key not in DISP:
            DISP[key] = Dispersion(lam, a, lattice=lattice)
        return DISP[key]
    for a, lam, case, scheme, xs, lat in jobs:
        get_disp(a, lam, lat)

    def work(job):
        a, lam, case, scheme, xs, lat = job
        d = get_disp(a, lam, lat)
        sp, Sp = make_species(d, case)
        gc = g_centre(d, Sp)
        lg = np.log10(gc) + np.linspace(-2.0, 1.5, NG)
        pts = [run_point(sp, 10 ** x, scheme=scheme, xs=xs) for x in lg]
        return {"alpha": a, "lam": lam, "case": case, "scheme": scheme, "xs": xs, "lattice": lat, "n": d.n,
                "kappa": d.kappa, "b": d.b, "Sp": Sp, "lead_ratio": d.ratio_small, "lg": lg.tolist(), "pts": pts}

    t0 = time.time()
    out = []
    with ThreadPoolExecutor(max_workers=8) as ex:
        for i, r in enumerate(ex.map(work, jobs)):
            out.append(r)
            if i % 10 == 0:
                print(f"{i+1}/{len(jobs)} done, {time.time()-t0:.0f} s", flush=True)
                json.dump(out, open("scan_results_partial.json", "w"))
    json.dump(out, open(outfile, "w"))
    print("finished", len(out), f"{time.time()-t0:.0f} s")
    return out


# ================================================================== analysis and report
CRITERIA = None
def analyse(res):
    import pandas as pd
    sigA = float(np.hypot(0.0102, np.log10(1 + AUGER_ESCALE)))   # 0.0102 dex: Poisson bootstrap of Table VI (2000 resamples)
    sigT = float(np.hypot(TA_EHALF_LOG[1], np.log10(1 + TA_ESCALE)))
    crit = {"Eh_Auger": ("dlogEh", 2 * sigA), "Eh_TA": ("dlogEh", 2 * sigT),
            "fp1": ("TS_1.0", 2.71), "fp0.1": ("TS_0.1", 2.71), "fp0.01": ("TS_0.01", 2.71)}
    rows = []
    for r in res:
        lg = np.array(r["lg"])
        for src in SOURCES:
            for cname, (key, thr) in crit.items():
                c = crossing(lg, [p[src][key] for p in r["pts"]], thr)
                rows.append(dict(alpha=r["alpha"], lam=r["lam"], case=r["case"], scheme=r["scheme"], xsec=r["xs"],
                                 lattice=bool(r["lattice"]), n=r["n"], kappa=r["kappa"], src=src, crit=cname, log_g=c))
    return pd.DataFrame(rows), sigA, sigT

if __name__ == "__main__":
    import os, json, pandas as pd
    from scipy.optimize import brentq
    if not os.path.exists("scan_results.json"):
        run_scan()
    res = json.load(open("scan_results.json"))
    df, sigA, sigT = analyse(res)
    ALPHAS = [round(3.0 + 0.05 * i, 2) for i in range(20)]
    DISPS = {(a, lam): Dispersion(lam, a) for a in ALPHAS for lam in (0.25, 0.5)}
    E1, E2 = 10 * EPL, 6e-8 * EPL
    Estar = E2 ** 2 / (1.5 * E1); dstar = Estar / E1          # longrange_dispersion.py interpolation point
    def dv_of_k(d, k, h=1e-4):
        return d.f(k) * (1 + (np.log(d.f(k * np.exp(h))) - np.log(d.f(k * np.exp(-h)))) / (2 * h))
    grb, phot = {}, {}
    for (a, lam), d in DISPS.items():
        grb[(a, lam)] = 10 ** brentq(lambda x: np.log(dv_of_k(d, 10 ** x * Estar / EPL)) - np.log(dstar), -10, 15)
        lEs = np.log10(1.377e17) + (d.n - 1) * (np.log10(4.02e17) - np.log10(1.377e17))   # Auger photon E*_n interpolation
        Es = 10 ** lEs * EV
        phot[(a, lam)] = 10 ** brentq(lambda x: np.log(2 * d.f(10 ** x * Es / EPL) * Es ** 2) - np.log(ME ** 2), -25, 10)
    base = df[(df.scheme == "K") & (df.xsec == "sophia") & (~df.lattice)]
    sysd = df[(df.src == "main") & (df.case == "universal") & np.isclose(df.lam, 0.5) & (~df.lattice)]
    pv = sysd.pivot_table(index=["alpha", "crit"], columns=["scheme", "xsec"], values="log_g")
    dthr = (pv[("thr", "sophia")] - pv[("K", "sophia")]).unstack("crit").dropna(how="all")
    dxs = (pv[("K", "atoyan")] - pv[("K", "sophia")]).unstack("crit").dropna(how="all")
    rows = []
    for a in ALPHAS:
        n = a - 2
        esc = (n + 2) / n * np.log10(1 + AUGER_ESCALE)
        r = dict(alpha=a, n=round(n, 2), kappa_lam025=DISPS[(a, 0.25)].kappa, kappa_lam05=DISPS[(a, 0.5)].kappa,
                 log_g_GRB_lam025=np.log10(grb[(a, 0.25)]), log_g_GRB_lam05=np.log10(grb[(a, 0.5)]),
                 log_g_AugerPhoton_lam025=np.log10(phot[(a, 0.25)]), log_g_AugerPhoton_lam05=np.log10(phot[(a, 0.5)]))
        for model, cases in (("universal", ["universal"]), ("parton", ["parton_low", "parton_high"])):
            for c in ("fp1", "fp0.1", "fp0.01", "Eh_Auger", "Eh_TA"):
                sub = base[np.isclose(base.alpha, a) & base.case.isin(cases) & (base.crit == c)]
                mn = sub[sub.src == "main"]
                if model == "parton":
                    mn = mn[mn.case == "parton_low"]
                mn = mn.sort_values("lam")
                v = sub.log_g.values
                sysup = max(float(np.interp(a, dthr.index.values, np.clip(dthr[c].values, 0, None))),
                            float(np.interp(a, dxs.index.values, np.clip(dxs[c].values, 0, None))))
                k = f"{model}_{c}"
                r[f"log_g_{k}_lam025"], r[f"log_g_{k}_lam05"] = mn.log_g.values[0], mn.log_g.values[1]
                r[f"log_g_{k}_lo"] = np.nanmin(v) - esc if np.isfinite(v).any() else np.nan
                r[f"log_g_{k}_hi"] = np.nanmax(v) + esc + sysup if np.isfinite(v).any() else np.nan
                r[f"nobound_{k}"] = f"{int(np.isnan(v).sum())}/{v.size}"
        rows.append(r)
    TAB = pd.DataFrame(rows)
    TAB.to_csv("uhecr_longrange_bounds_table.csv", index=False, float_format="%.3f")
    df.to_csv("uhecr_longrange_scan_crossings.csv", index=False, float_format="%.3f")

    # ---------------- validation and cross-checks
    L = []
    P = L.append
    P("UHECR bound on the long-range substrate model (model B), 3 <= alpha < 4  -- uhecr_longrange_bounds.py")
    P("Grain a = g l_P; all bounds are upper limits on log10(g). Order-of-magnitude, semi-analytic (continuous losses).")
    P("")
    P("[1] Validation of the Lorentz-invariant propagation")
    Ev = np.array([7e19, 1e20, 3e20, 1e21]) * EV
    for xs in ("sophia", "atoyan"):
        l, _ = pion_rates(Ev, T0, xs=xs)
        P(f"  photopion energy-loss length ({xs:6s}) at 7e19, 1e20, 3e20, 1e21 eV: " + ", ".join(f"{x:.1f}" for x in 1 / l) + " Mpc")
    P("  reference (Atoyan & Dermer 2003, within 2-10 % of Stanev et al. 2000): 650, 154, 22.0, 14.1 Mpc")
    lb = pair_loss(10 ** np.array([19.0, 19.5, 20.0]) * EV, T0)
    P("  pair-production loss length at 1e19, 10^19.5, 1e20 eV: " + ", ".join(f"{x:.0f}" for x in 1 / lb) + " Mpc")
    z0, l0, d0 = li_traj("sophia")
    for gg in (2.1, 2.4, 2.7):
        P(f"  LI pure-proton E_1/2 (gamma_g = {gg}, m = 0, z_max = 3): 10^{E_half(LE_OBS, spectrum(z0, l0, d0, gamma_g=gg)):.3f} eV"
          "   (Berezinsky et al. 2006: 10^19.72 for 2.1 <= gamma_g <= 2.7)")
    P(f"  Auger E_1/2 computed here from PRD 102, 062005 Table VI (same definition): 10^{auger_ehalf():.3f} eV;"
      f" sigma = {sigA:.3f} dex (stat 0.010 (+) 14 % energy scale)")
    P(f"  TA SD E_1/2 = 10^{TA_EHALF_LOG[0]} +- {TA_EHALF_LOG[1]} (ICRC2019); sigma = {sigT:.3f} dex incl. 21 % energy scale")
    J0 = spectrum(z0, l0, d0)
    P(f"  LI pure-proton model, counts in Auger bins 19.75..20.35 normalised to the 10^19.65 bin: "
      + ", ".join(f"{x:.1f}" for x in REF_N * bin_counts(J0)) + f"   (observed: {', '.join(map(str, LIK_N))})")
    P("")
    P("[2] Model-B dispersion: kappa_exact = 2 lam (alpha-1) Gamma(1-alpha) sin(pi(alpha-1)/2) / v0, b = kappa/(n+1)")
    P("  alpha  n     kappa(0.25) kappa(0.5)  f/(b k^n) at k=1e-30 (lam 0.5)")
    for a in (3.0, 3.25, 3.5, 3.75, 3.9, 3.95):
        P(f"  {a:4.2f}  {a-2:4.2f}  {DISPS[(a,0.25)].kappa:9.4f}  {DISPS[(a,0.5)].kappa:9.4f}   {DISPS[(a,0.5)].ratio_small:.4f}")
    P("")
    P("[3] Cross-checks against integer-n literature")
    lat = df[df.lattice & (df.src == "main") & (df.scheme == "K")].pivot_table(index="case", columns="crit", values="log_g")
    for case in lat.index:
        P(f"  n = 2 lattice ({case:11s}): log10 g < " + ", ".join(f"{c} {lat.loc[case, c]:.2f}" for c in ("fp1", "fp0.1", "fp0.01", "Eh_Auger")))
    eta = {c: (10 ** lat.loc["universal", c]) ** 2 / 12 for c in ("fp1", "fp0.1", "Eh_Auger")}
    P("    -> universal lattice |eta| (E^2 = p^2 + eta p^4/M_Pl^2, eta = -g^2/12) < " + ", ".join(f"{k} {v:.1e}" for k, v in eta.items()))
    P("    Maccione et al. 2009: |eta_p| < 1e-6 generic, 1e-3 where eta_p ~ eta_pi < 0. NOT reproduced: with eta_p = eta_pi = -1e-3")
    dl = Dispersion(0.0, 4.0, lattice=True)
    l, _ = pion_rates(10 ** np.array([19.4, 19.6, 19.8, 20.0]) * EV, T0, Species(dl, "universal"), np.sqrt(12e-3))
    P("    this code's photopion loss length at 10^19.4, 19.6, 19.8, 20.0 eV is " + ", ".join(f"{x:.1e}" for x in 1 / l)
      + " Mpc (photopion production switched off).")
    K = MPI / (MPI + MP)
    for lam in (0.25, 0.5):
        d = DISPS[(3.0, lam)]
        gMH = 1.67e-45 / (2 * K * (1 - K)) * 1e9 * EPL / d.kappa
        s = TAB[TAB.alpha == 3.0].iloc[0]
        P(f"  n = 1 (alpha = 3, lam = {lam}): this work log10 g < {s[f'log_g_universal_fp1_lam0{str(lam)[2:]}']:.2f} (pure p),"
          f" {s[f'log_g_universal_fp0.1_lam0{str(lam)[2:]}']:.2f} (10 % p); Martinez-Huerta & Perez-Lorenzana 2017 critical"
          f" Upsilon_1 -> log10 g = {np.log10(gMH):.2f}; JLM via Mattingly |f3| < O(1e-14) -> log10 g < {np.log10(1e-14/d.kappa):.2f}")
    P("")
    P("[4] Bounds on log10(a/l_P) vs alpha (main source: gamma_g 2.4, m 0, E_cut 10^21.5 eV; lam = 0.5 / 0.25; band = all")
    P("    variants (6 source models x 2 lam [x S bracket]) +- energy-scale term (n+2)/n x 0.057 dex + scheme/cross-section term)")
    hdr = "  alpha  GRB(0.5)  AugerPh(0.5) | univ p=1   univ 10%p [band]      univ 1%p | parton p=1  parton 10%p [band]     parton 1%p"
    P(hdr)
    for _, s in TAB.iterrows():
        P(f"  {s.alpha:4.2f}  {s.log_g_GRB_lam05:7.2f}  {s.log_g_AugerPhoton_lam05:8.2f}    | {s['log_g_universal_fp1_lam05']:7.2f}"
          f"  {s['log_g_universal_fp0.1_lam05']:7.2f} [{s['log_g_universal_fp0.1_lo']:6.2f},{s['log_g_universal_fp0.1_hi']:6.2f}]"
          f"  {s['log_g_universal_fp0.01_lam05']:7.2f}({s['nobound_universal_fp0.01']}) | {s['log_g_parton_fp1_lam05']:7.2f}"
          f"  {s['log_g_parton_fp0.1_lam05']:7.2f} [{s['log_g_parton_fp0.1_lo']:6.2f},{s['log_g_parton_fp0.1_hi']:6.2f}]"
          f"  {s['log_g_parton_fp0.01_lam05']:7.2f}({s['nobound_parton_fp0.01']})")
    P("  (k/m) after the 1 % columns: k of m variants give no bound inside the scanned range (marginal case).")
    P("  E_1/2 criteria (pure protons, Auger 2 sigma / TA 2 sigma) are 0.0-0.7 dex weaker than the pure-proton count test:")
    for a in (3.0, 3.5, 3.95):
        s = TAB[TAB.alpha == a].iloc[0]
        P(f"    alpha {a}: universal Eh_Auger {s['log_g_universal_Eh_Auger_lam05']:.2f}, Eh_TA {s['log_g_universal_Eh_TA_lam05']:.2f};"
          f" parton Eh_Auger {s['log_g_parton_Eh_Auger_lam05']:.2f}")
    for k in ("universal_fp1", "universal_fp0.1", "universal_fp0.01", "parton_fp1", "parton_fp0.1", "parton_fp0.01"):
        P(f"  weakest over alpha in [3, 3.95], {k:16s}: central log10 g < {TAB[f'log_g_{k}_lam05'].max():.2f} (lam 0.5),"
          f" {TAB[f'log_g_{k}_lam025'].max():.2f} (lam 0.25); upper band edge {TAB[f'log_g_{k}_hi'].max():.2f}")
    P("  Scheme systematics (universal, lam 0.5): threshold-only shift minus K-shift, cross-section Atoyan minus SOPHIA [dex]:")
    for a in dthr.index:
        P(f"    alpha {a}: thr " + ", ".join(f"{c} {dthr.loc[a, c]:+.2f}" for c in ("fp1", "fp0.1", "Eh_Auger"))
          + " | atoyan " + ", ".join(f"{c} {dxs.loc[a, c]:+.2f}" for c in ("fp1", "fp0.1", "Eh_Auger")))
    P("")
    P("[5] Nuclei (photodisintegration on the CMB, one-nucleon emission)")
    P("  Superposition / parton picture (Auger 2022 eq. 6.1-6.3): D_A = 0 at first order -> no threshold change, no bound.")
    P("  Universal coefficients: energy at which the GDR threshold rises by 20 MeV (nucleus rest frame), lam = 0.5:")
    mN = 0.9315
    for a in (3.0, 3.5, 3.95):
        d = DISPS[(a, 0.5)]
        for gl, tag in ((TAB[TAB.alpha == a].iloc[0]["log_g_universal_fp0.1_lam05"], "at proton bound (10 % p)"), (0.0, "at g = 1")):
            g = 10 ** gl
            out = []
            for A in (4, 14, 28, 56):
                le = np.linspace(17, 23, 3001); EA = 10 ** le * EV; k = g * EA / EPL
                Dsh = 2 * EA ** 2 * (d.f(k) - (1 - 1 / A) * d.f((1 - 1 / A) * k) - d.f(k / A) / A) / (2 * A * mN)
                i = int(np.argmax(Dsh >= 0.02))
                out.append(f"A={A}: " + ("<10^17" if i == 0 else f"10^{le[i]:.2f}"))
            P(f"    alpha {a}, {tag:25s}: " + ", ".join(out) + " eV")
    open("uhecr_longrange_output.txt", "w", encoding="utf8").write("\n".join(L) + "\n")
    print("\n".join(L))

    # ---------------- figure
    import matplotlib as mpl
    import matplotlib.pyplot as plt
    try:
        apply_figure_style(sizes=(8, 7, 6))            # figure-style helper when available
    except NameError:
        pass
    d35 = DISPS[(3.5, 0.5)]; sp35 = Species(d35, "universal")
    leA = np.arange(19.3, 21.01, 0.01); EA = 10 ** leA * EV
    cols_a = {0: "#222222", 1e-8: "#9ecae1", 2.3e-8: "#4292c6", 1e-7: "#08519c"}
    lab = {0: "Lorentz invariant", 1e-8: "a = 1×10⁻⁸ l_P", 2.3e-8: "a = 2.3×10⁻⁸ l_P", 1e-7: "a = 1×10⁻⁷ l_P"}
    cU, cP, cG, cPh, grey = "#1f5fa8", "#d9822b", "#7f7f7f", "#555555", "#8c8c8c"
    # STANDALONE_STYLE: font sizes matching the committed figure (drawn with the publication style loaded)
    plt.rcParams.update({'font.size': 7, 'axes.titlesize': 8, 'axes.labelsize': 8, 'xtick.labelsize': 6.5,
                         'ytick.labelsize': 6.5, 'legend.fontsize': 6.5, 'legend.frameon': False,
                         'axes.spines.top': False, 'axes.spines.right': False, 'xtick.direction': 'out',
                         'ytick.direction': 'out'})
    fig, (axA, axB) = plt.subplots(1, 2, figsize=(7.2, 3.2), gridspec_kw=dict(width_ratios=[1, 1.35], wspace=0.32))
    with np.errstate(divide="ignore"):
        for g, c in cols_a.items():
            lpi, _ = pion_rates(EA, T0, sp35 if g else None, g)
            y = np.where(lpi > 0, 1 / np.where(lpi > 0, lpi, 1), np.nan)
            axA.plot(10 ** leA, y, color=c, lw=1.4 if g == 0 else 1.1, label=lab[g])
    axA.set_xscale("log"); axA.set_yscale("log"); axA.set_ylim(8, 3e4); axA.set_xlim(10 ** 19.3, 1e21)
    axA.xaxis.set_minor_formatter(mpl.ticker.NullFormatter())
    axA.set_xticks([10 ** 19.5, 1e20, 10 ** 20.5, 1e21]); axA.set_xticklabels(["3×10¹⁹", "10²⁰", "3×10²⁰", "10²¹"])
    axA.set_xlabel("proton energy (eV)"); axA.set_ylabel("photopion energy-loss length (Mpc)")
    axA.set_title("Slowing switches photopion losses off", loc="left")
    axA.legend(loc="lower left", frameon=False, fontsize=6, title="α = 3.5, λ = 0.5, universal", title_fontsize=6, handlelength=1.5)
    a = TAB.alpha.values
    def band(lo, hi, c, al=0.18):
        axB.fill_between(a, lo, hi, color=c, alpha=al, lw=0)
    band(TAB.log_g_GRB_lam05, TAB.log_g_GRB_lam025, cG, 0.35)
    axB.plot(a, TAB.log_g_GRB_lam05, color=cG, lw=1.2)
    axB.plot(a, TAB["log_g_AugerPhoton_lam05"], color=cPh, lw=1.0, ls=":")
    band(TAB["log_g_universal_fp0.1_lo"], TAB["log_g_universal_fp0.1_hi"], cU)
    axB.plot(a, TAB["log_g_universal_fp0.1_lam05"], color=cU, lw=1.6)
    axB.plot(a, TAB["log_g_universal_fp1_lam05"], color=cU, lw=1.0, ls="--")
    band(TAB["log_g_parton_fp0.1_lo"], TAB["log_g_parton_fp0.1_hi"], cP)
    axB.plot(a, TAB["log_g_parton_fp0.1_lam05"], color=cP, lw=1.6)
    axB.plot(a, TAB["log_g_parton_fp1_lam05"], color=cP, lw=1.0, ls="--")
    axB.axhline(0, color="k", lw=0.6)
    axB.set_xlim(2.98, 3.97); axB.set_ylim(-16.5, 8.5)
    axB.set_xlabel("coupling fall-off exponent α  (n = α − 2)")
    axB.set_ylabel("largest allowed grain, log₁₀(a / l_P)")
    axB.set_title("Cosmic-ray protons would close the 3 < α < 4 window", loc="left")
    axB.text(3.45, 2.3, "GRB photon timing (indicative)", color=cG, fontsize=7)
    axB.text(3.80, 0.45, "Planck length", fontsize=6, color="k")
    axB.text(3.56, -1.9, "Auger photons, if protons\nreach 10²⁰ eV (interpolated)", color=cPh, fontsize=6)
    axB.text(3.03, -4.6, "composite hadrons\n(parton suppression)", color=cP, fontsize=7)
    axB.text(3.30, -12.8, "universal coefficients", color=cU, fontsize=7)
    axB.text(3.63, -10.8, "solid: 10 % protons at 46 EeV\ndashed: pure protons", fontsize=6, color=grey)
    axB.text(3.30, -15.6, "no protons above ~10¹⁹·⁵ eV: no bound", fontsize=6, color=grey)
    for ax, letter in ((axA, "a"), (axB, "b")):
        ax.text(-0.16, 1.06, letter, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom")
    fig.savefig("uhecr_longrange_bounds.png", dpi=300, bbox_inches="tight")
