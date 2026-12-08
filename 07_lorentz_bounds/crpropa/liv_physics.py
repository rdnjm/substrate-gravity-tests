"""LIV physics for the parton-composite lattice (n = 2, universal subluminal coefficient).

Dispersion of species X with momentum p (natural units, energies in eV):
    E = p + m^2/(2p) - (xi/2) S_X p^3,     xi = (a/l_P)^2 / (12 M_P^2)
xi: nearest-neighbour lattice term a^2/12, with M_P the non-reduced Planck mass. With this normalisation
p_VC(p -> p pi0) = 10^19.674 (a/l_P)^-1/2 eV, the value used in crpropa_handoff.md.
S_X: dimension-6 content of species X, Gagnon & Moore, PRD 70, 065002 (2004), Table II totals.

Emission channels (all thresholds scale as (a/l_P)^-1/2; see threshold_scan()):
  pion   : N -> N pi      (pi0 : pi+- = 1 : 2)
  gamma  : N -> N gamma
  ee     : N -> N e+ e-
  egamma : e -> e gamma   (applied to electrons from 'ee' and, as an upper bracket, in the EM cascade)
Photon pair production gamma gamma_b -> e+ e-: kinematic threshold
    s - Delta >= 4 m_e^2,   Delta = xi E^4 (S_gamma - S_e/4)
Cross section: Breit-Wheeler evaluated at s - Delta (as in Galaverni & Sigl 2008, here with electron LIV kept).
PAIR_MODE selects the threshold shift (set before building EM tables; em_tables.py --pair):
  "sym"  : Delta at the symmetric e+e- split (y = 1/2), the default used for the 5 Dec 2026 results.
  "asym" : exact collinear kinematic threshold, minimised over the split y (Jacobson, Liberati & Mattingly 2002):
           4 E eps >= m^2/u + xi E^4 (S_gamma - S_e (1 - 3u)),  u = y(1-y) <= 1/4;
           the minimum is at u* = min(m / (E^2 sqrt(3 xi S_e)), 1/4). With subluminal electrons the minimum moves to
           an asymmetric split above ~10^17.4 (a/l_P)^-1/2 eV and Delta -> xi E^4 (S_gamma - S_e), 0.090 x "sym".
  "li"   : Delta = 0 (Lorentz-invariant attenuation; the most conservative bracket for photon survival).
"""
import numpy as np

M_P_EV = 1.22089e28            # non-reduced Planck mass [eV]
ME_EV = 0.51099895e6           # electron mass [eV]
MP_EV, MN_EV = 938.272e6, 939.565e6
MPI0_EV, MPIC_EV = 134.977e6, 139.570e6
RE_M = 2.8179403262e-15        # classical electron radius [m]
S = dict(p=0.546e-2, n=0.553e-2, pi=1.14e-2, gamma=76.9e-2, e=71.6e-2)   # G&M Table II totals
XI_LP = 1.0 / (12.0 * M_P_EV ** 2)  # xi at a = l_P [eV^-2]

# log10(E_th / eV) at a = l_P and the hardest final-state momentum fraction at threshold.
# Values from threshold_scan() (tests/test_liv_physics.py recomputes and checks them).
LOG_ETH_LP = {"pion": 19.6735, "gamma": 19.0376, "ee": 19.0458, "egamma": 18.0439}
Y_THR = {"pion": 0.8914, "gamma": 0.6736, "ee": 0.6743, "egamma": 0.9882}

DEFAULT_FLAGS = dict(pion=True, gamma=True, ee=True, egamma=True,
                     ee_branch=0.0,    # share of emissions going to e+e- where both gamma and ee are open
                     pi0_share=1.0 / 3.0)


def eth(channel, log_a):
    """Threshold energy [eV] of `channel` for grain size a = 10^log_a l_P."""
    return 10.0 ** (LOG_ETH_LP[channel] - 0.5 * log_a)


# ----------------------------------------------------------------- thresholds (verification)
def _two_body(m_in, S_in, m1, S1, m2, S2):
    from scipy.optimize import minimize_scalar

    def F(y):
        num = m1 ** 2 / (1 - y) + (m2 ** 2 / y if m2 > 0 else 0.0) - m_in ** 2
        den = S1 * (1 - y) ** 3 + S2 * y ** 3 - S_in
        return num / den if (den > 0 and num > 0) else np.inf
    ys = np.linspace(1e-4, 1 - 1e-6, 40001)
    y0 = ys[np.argmin([F(y) for y in ys])]
    r = minimize_scalar(F, bounds=(max(1e-7, y0 - 1e-3), min(1 - 1e-9, y0 + 1e-3)), method="bounded",
                        options={"xatol": 1e-11})
    return r.fun, r.x


def _three_body_pee():
    from scipy.optimize import minimize
    mp, me = MP_EV, ME_EV

    def F(v):
        x1, x2 = v
        x = x1 + x2
        if x1 <= 0 or x2 <= 0 or x >= 1:
            return np.inf
        num = mp ** 2 / (1 - x) + me ** 2 / x1 + me ** 2 / x2 - mp ** 2
        den = S["p"] * (1 - x) ** 3 + S["e"] * (x1 ** 3 + x2 ** 3) - S["p"]
        return num / den if den > 0 else np.inf
    best = min((minimize(F, [a, b], method="Nelder-Mead",
                         options={"xatol": 1e-12, "fatol": 1e-6, "maxiter": 20000})
                for a in np.linspace(0.05, 0.9, 18) for b in [1e-6, 1e-4, 1e-2, 0.1] if a + b < 1),
               key=lambda r: r.fun)
    return best.fun, max(best.x)


def threshold_scan():
    """Recompute LOG_ETH_LP and Y_THR. Collinear thresholds: p^4 xi = min_y [masses]/[S bracket]."""
    rows = {"pion": _two_body(MP_EV, S["p"], MP_EV, S["p"], MPI0_EV, S["pi"]),
            "pion_charged": _two_body(MP_EV, S["p"], MN_EV, S["n"], MPIC_EV, S["pi"]),
            "gamma": _two_body(MP_EV, S["p"], MP_EV, S["p"], 0.0, S["gamma"]),
            "ee": _three_body_pee(),
            "egamma": _two_body(ME_EV, S["e"], ME_EV, S["e"], 0.0, S["gamma"])}
    return {k: (0.25 * np.log10(F / XI_LP), y) for k, (F, y) in rows.items()}


# ----------------------------------------------------------------- source cooling
_GL_U, _GL_W = np.polynomial.legendre.leggauss(4)
_GL_U = 0.5 * (_GL_U + 1.0)
_GL_W = 0.5 * _GL_W


def cool_nucleon(E, log_a, flags=None):
    """Instantaneous cooling of a nucleon of energy E [eV] (G&M: above-threshold emission is fast on
    astrophysical scales). Every emission is taken at the threshold fraction Y_THR (order-of-magnitude
    bookkeeping). Returns (E_final, photons, lost) with photons a list of (E_gamma, expected number) and
    lost the energy carried off by neutrinos/muons or electrons that do not convert."""
    f = dict(DEFAULT_FLAGS, **(flags or {}))
    th = {c: eth(c, log_a) for c in LOG_ETH_LP}
    photons, lost = [], 0.0
    for _ in range(10000):
        if f["pion"] and E > th["pion"]:
            Epi = Y_THR["pion"] * E
            E -= Epi
            w0 = f["pi0_share"]
            for u, w in zip(_GL_U, _GL_W):      # pi0 -> 2 gamma, lab energy share u flat on [0, 1]
                photons.append((u * Epi, w0 * w))
                photons.append(((1 - u) * Epi, w0 * w))
            lost += (1 - w0) * Epi               # charged pions -> mu nu
            continue
        g_open = f["gamma"] and E > th["gamma"]
        e_open = f["ee"] and E > th["ee"]
        if g_open or e_open:
            share_ee = (f["ee_branch"] if g_open else 1.0) if e_open else 0.0
            if share_ee < 1.0:                   # N -> N gamma part
                photons.append((Y_THR["gamma"] * E, 1.0 - share_ee))
            if share_ee > 0.0:                   # N -> N e+e-: leading electron at Y_THR['ee']
                Ee = Y_THR["ee"] * E
                if f["egamma"] and Ee > th["egamma"]:
                    ph, l2 = _cool_electron(Ee, th["egamma"])
                    photons += [(x, w * share_ee) for x, w in ph]
                    lost += l2 * share_ee
                else:
                    lost += Ee * share_ee
            y = (1 - share_ee) * Y_THR["gamma"] + share_ee * Y_THR["ee"]
            E -= y * E
            continue
        break
    return E, photons, lost


def _cool_electron(Ee, th_e):
    ph = []
    while Ee > th_e:
        Eg = Y_THR["egamma"] * Ee
        ph.append((Eg, 1.0))
        Ee -= Eg
    return ph, Ee                                # residual electron energy is dropped


def min_open_threshold(log_a, flags=None):
    f = dict(DEFAULT_FLAGS, **(flags or {}))
    c = [eth(k, log_a) for k in ("pion", "gamma", "ee") if f[k]]
    return min(c) if c else np.inf


# ----------------------------------------------------------------- Breit-Wheeler
def bw_sigma(s):
    """Breit-Wheeler cross section [m^2] at CM energy squared s [eV^2]."""
    s = np.atleast_1d(np.asarray(s, float))
    out = np.zeros_like(s)
    m = s > 4 * ME_EV ** 2
    b2 = 1 - 4 * ME_EV ** 2 / s[m]
    b = np.sqrt(b2)
    out[m] = 0.5 * np.pi * RE_M ** 2 * (1 - b2) * ((3 - b2 ** 2) * np.log((1 + b) / (1 - b)) - 2 * b * (2 - b2))
    return out


class BWIntegrals:
    """I0(X) = int_{4m^2}^X sigma dt,  I1(X) = int_{4m^2}^X t sigma dt (t = s, eV^2)."""

    def __init__(self, xmax=1e26, n=60000):
        s0 = 4 * ME_EV ** 2
        lx = np.linspace(0.0, np.log(xmax / s0), n)   # ln(t/s0)
        t = s0 * np.exp(lx)
        sig = bw_sigma(t * (1 + 1e-15))
        d = np.diff(lx)
        f0 = sig * t                                    # dt = t dlx
        f1 = sig * t * t
        self.lx = lx
        self.I0 = np.concatenate([[0.0], np.cumsum(0.5 * (f0[1:] + f0[:-1]) * d)])
        self.I1 = np.concatenate([[0.0], np.cumsum(0.5 * (f1[1:] + f1[:-1]) * d)])
        self.s0 = s0

    def F(self, X, Delta):
        """int_{s_min}^{X} s sigma(s - Delta) ds = I1(X - D) + D I0(X - D); zero below threshold."""
        Y = np.asarray(X, float) - Delta
        ok = Y > self.s0
        ly = np.log(np.where(ok, Y, self.s0) / self.s0)
        i0 = np.interp(ly, self.lx, self.I0)
        i1 = np.interp(ly, self.lx, self.I1)
        return np.where(ok, i1 + Delta * i0, 0.0)


PAIR_MODE = "sym"


def pair_delta(E, log_a, mode=None):
    """LIV threshold shift Delta [eV^2] for a photon of energy E [eV]; log_a=None -> Lorentz invariant.
    mode: "sym" | "asym" | "li" (default PAIR_MODE); see the module docstring."""
    E = np.asarray(E, float)
    mode = PAIR_MODE if mode is None else mode
    if log_a is None or mode == "li":
        return np.zeros_like(E)
    xi = XI_LP * 10.0 ** (2 * log_a)
    if mode == "sym":
        return xi * E ** 4 * (S["gamma"] - S["e"] / 4.0)
    if mode == "asym":
        u = np.minimum(ME_EV / (E ** 2 * np.sqrt(3.0 * xi * S["e"])), 0.25)
        return ME_EV ** 2 / u + xi * E ** 4 * (S["gamma"] - S["e"] * (1.0 - 3.0 * u)) - 4.0 * ME_EV ** 2
    raise ValueError(f"unknown pair mode {mode}")


def pair_rate(E, dn_deps, z, log_a, bw=None, nu=400, eps_max=100.0):
    """Interaction rate [1/m] of photons with energies E [eV] (array) at redshift z on an isotropic
    background with physical spectral density dn_deps(eps, z) [1/(m^3 eV)] (callable, eps in eV).
    Gamma = 1/(8E^2) int_{eps_th} deps n(eps)/eps^2 F(4 E eps); eps grid adapted to the threshold
    eps_th = (4 m_e^2 + Delta)/(4E), geometric in ln(eps/eps_th) so the near-threshold region is resolved."""
    bw = bw or BWIntegrals()
    E = np.atleast_1d(np.asarray(E, float))
    D = pair_delta(E, log_a)
    eth_ = (bw.s0 + D) / (4.0 * E)
    umax = np.log(eps_max / eth_)
    g = np.logspace(-7, 0, nu)
    u = np.clip(umax, 0, None)[:, None] * g[None, :]
    eps = eth_[:, None] * np.exp(u)
    Fm = bw.F(4.0 * E[:, None] * eps, D[:, None])
    f = dn_deps(eps, z) / eps * Fm                      # n/eps^2 * eps  (integration in ln eps = u)
    out = np.trapezoid(f, u, axis=1) / (8.0 * E ** 2)
    return np.where(umax > 0, out, 0.0)


# ----------------------------------------------------------------- photon fields
K_B_EV = 8.617333262e-5
HC_EV_M = 1.23984198e-6         # h c [eV m]


def cmb_dn_deps(eps, z=0.0, T0=2.73):
    """Physical CMB spectral density [1/(m^3 eV)] at redshift z (CRPropa uses T0 = 2.73 K)."""
    T = T0 * (1 + z)
    x = np.minimum(eps / (K_B_EV * T), 700.0)
    return 8 * np.pi * eps ** 2 / HC_EV_M ** 3 / np.expm1(x)


class TabField:
    """Tabulated field from CRPropa getPhotonDensity: G(eps_c, z) = eps dn/deps, comoving, 1/m^3, with the
    energy argument a comoving energy. Physical density: n(eps, z) = (1+z)^3 G(eps/(1+z), z) / eps.
    G may be 1-D (redshift independent, CRPropa isRedshiftDependent = false) or 2-D on a z grid."""

    def __init__(self, eps_eV, G, zgrid=None):
        G = np.atleast_2d(np.asarray(G, float))
        self.le = np.log(eps_eV)
        self.lg = np.log(np.where(G > 0, G, 1e-300))
        self.zg = None if zgrid is None else np.asarray(zgrid, float)

    def _g(self, le, z):
        if self.zg is None or len(self.zg) == 1:
            lg = np.interp(le, self.le, self.lg[0])
        else:
            i = int(np.clip(np.searchsorted(self.zg, z) - 1, 0, len(self.zg) - 2))
            w = np.clip((z - self.zg[i]) / (self.zg[i + 1] - self.zg[i]), 0, 1)
            lg = (1 - w) * np.interp(le, self.le, self.lg[i]) + w * np.interp(le, self.le, self.lg[i + 1])
        g = np.exp(lg)
        return np.where((le < self.le[0]) | (le > self.le[-1]) | (lg < -600), 0.0, g)

    def dn_deps(self, eps, z=0.0):
        return (1 + z) ** 3 * self._g(np.log(eps / (1 + z)), z) / eps
