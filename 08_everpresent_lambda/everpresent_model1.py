"""Everpresent Lambda, Model 1 (Das, Nasiri & Yazdi, JCAP 10 (2023) 047, arXiv:2304.03819, Sec. 3.1 and 4.2;
Ahmed, Dodelson, Greene & Sorkin, PRD 69, 103523 (2004)), vectorised over realisations.

Units: c = 1, H_*^2 = 8 pi G rho_m0 / 3 = 1 (so lengths in c/H_*). Then
    H^2(a) = a^-3 + r a^-4 + Lambda/3,     r = Omega_r h^2 / Omega_m h^2,
    V(tau) = (4 pi/3) int_{0}^{tau} a(tau')^4 (tau - tau')^3 dtau'   (past light-cone four-volume, Das I Eq. 4.4),
    W_i = W_{i-1} + sqrt(V_i - V_{i-1}) xi_i,    Lambda_i = Lbar + 8 pi alpha W_i / V_i   (Das I Eqs. 4.11-4.12, S0 = 0).
Lbar = 0 is Model 1 as published (zero mean). Lbar > 0 is the "constant mean + fluctuation" variant suggested by
Tsilioukas (arXiv:2611.06102), who supplies the mean but no fluctuation dynamics; this combination is our construction.

Stepping: n equal steps in a from a = 1/n to 1 (Das I: n = 10,000, i_initial = 1), Lambda from the previous step used
for d tau/da (Das I step 2), Simpson rule within a step (Das use Romberg). Start: W = 0, and tau and V from the
matter+radiation solution at a = 1/n (Das use V0 = 1 in units not stated; with S0 = 0 the late-time Lambda is
dominated by late increments of W, so this choice affects early crashes, not the BAO-era expansion).
Crash: H^2 <= 0 at any evaluation point before a = 1 (realisation discarded, as in Das I Sec. 4.3).
"""
import numpy as np

OMEGA_R_H2 = 4.18e-5     # photons + 3 massless neutrinos (T_CMB = 2.7255 K)

def _f(a, r, lam):
    """d tau / d a = 1/(a^2 H); returns (value, ok)."""
    arg = a + r + a ** 4 * lam / 3.0
    ok = arg > 0
    return 1.0 / np.sqrt(np.where(ok, arg, 1.0)), ok

def simulate(xi, alpha, lbar=0.0, omh2=0.14, n=10000, a_store=0.28):
    """xi: (n, R) standard normals; alpha, lbar: scalars or (R,) arrays.
    Returns dict with a_grid (stored a >= a_store), H2 (nstore, R), alive (R,), lam_final, tau, V."""
    R = xi.shape[1]
    r = OMEGA_R_H2 / omh2
    alpha = np.broadcast_to(np.asarray(alpha, float), (R,)); lbar = np.broadcast_to(np.asarray(lbar, float), (R,))
    da = 1.0 / n
    a0 = da
    # matter+radiation start: tau(a) = 2(sqrt(a+r) - sqrt(r)); I_j = int a^4 tau^j dtau by fine quadrature
    aa = np.linspace(0, a0, 2001); ff = 1 / np.sqrt(aa + r); tt = 2 * (np.sqrt(aa + r) - np.sqrt(r))
    I = np.array([np.trapezoid(aa ** 4 * tt ** j * ff, aa) for j in range(4)])
    tau = np.full(R, tt[-1]); Ij = [np.full(R, I[j]) for j in range(4)]
    V = (4 * np.pi / 3) * (tau ** 3 * Ij[0] - 3 * tau ** 2 * Ij[1] + 3 * tau * Ij[2] - Ij[3])
    W = np.zeros(R); lam = lbar.copy(); alive = np.ones(R, bool)
    i_store = int(np.ceil(a_store * n)); a_grid = np.arange(i_store, n + 1) / n
    H2 = np.empty((len(a_grid), R))
    for i in range(2, n + 1):
        a_prev, a = (i - 1) * da, i * da; am = a_prev + da / 2
        f0, ok0 = _f(a_prev, r, lam); fm, okm = _f(am, r, lam); f1, ok1 = _f(a, r, lam)
        alive &= ok0 & okm & ok1
        tau_m = tau + da / 4 * (f0 + fm)               # trapezoid to the midpoint
        tau_1 = tau + da / 6 * (f0 + 4 * fm + f1)      # Simpson
        for j in range(4):
            g0 = a_prev ** 4 * tau ** j * f0; gm = am ** 4 * tau_m ** j * fm; g1 = a ** 4 * tau_1 ** j * f1
            Ij[j] = Ij[j] + da / 6 * (g0 + 4 * gm + g1)
        tau = tau_1
        Vn = (4 * np.pi / 3) * (tau ** 3 * Ij[0] - 3 * tau ** 2 * Ij[1] + 3 * tau * Ij[2] - Ij[3])
        W = W + np.sqrt(np.maximum(Vn - V, 0.0)) * xi[i - 1]
        V = Vn
        lam = lbar + 8 * np.pi * alpha * W / V
        if i >= i_store:
            H2[i - i_store] = a ** -3 + r * a ** -4 + lam / 3.0
    alive &= (H2[-1] > 0)
    return dict(a_grid=a_grid, H2=H2, alive=alive, lam_final=lam, tau=tau, V=V, r=r)

def xi_for_seeds(seeds, n=10000):
    """Common random numbers: seed s always gives the same sequence xi_1..xi_n."""
    return np.stack([np.random.default_rng(int(s)).standard_normal(n) for s in seeds], axis=1)


def simulate_bao(xi, alpha, lbar=0.0, omh2=0.14, n=10000, a_min=0.28, cols=None):
    """Same dynamics as simulate(), but accumulates comoving distance on the fly and returns only what the BAO
    likelihood needs: H and X = int_{a_min}^{a} da/(a^2 H) at the DESI redshifts, plus H2(a=1) and survival."""
    from bao_likelihood import Z
    R = xi.shape[1] if cols is None else len(cols); r = OMEGA_R_H2 / omh2
    alpha = np.broadcast_to(np.asarray(alpha, float), (R,)); lbar = np.broadcast_to(np.asarray(lbar, float), (R,))
    da = 1.0 / n; a0 = da
    aa = np.linspace(0, a0, 2001); ff = 1 / np.sqrt(aa + r); tt = 2 * (np.sqrt(aa + r) - np.sqrt(r))
    I = np.array([np.trapezoid(aa ** 4 * tt ** j * ff, aa) for j in range(4)])
    tau = np.full(R, tt[-1]); Ij = [np.full(R, I[j]) for j in range(4)]
    V = (4 * np.pi / 3) * (tau ** 3 * Ij[0] - 3 * tau ** 2 * Ij[1] + 3 * tau * Ij[2] - Ij[3])
    W = np.zeros(R); lam = lbar.copy(); alive = np.ones(R, bool)
    a_pts = np.unique(1 / (1 + Z)); Hp = np.full((len(a_pts), R), np.nan); Xp = np.full((len(a_pts), R), np.nan)
    i_min = int(np.ceil(a_min * n)); X = np.zeros(R); g_prev = None; H_prev = None
    for i in range(2, n + 1):
        a_prev, a = (i - 1) * da, i * da; am = a_prev + da / 2
        f0, ok0 = _f(a_prev, r, lam); fm, okm = _f(am, r, lam); f1, ok1 = _f(a, r, lam)
        alive &= ok0 & okm & ok1
        tau_m = tau + da / 4 * (f0 + fm); tau_1 = tau + da / 6 * (f0 + 4 * fm + f1)
        for j in range(4):
            Ij[j] = Ij[j] + da / 6 * (a_prev ** 4 * tau ** j * f0 + 4 * am ** 4 * tau_m ** j * fm + a ** 4 * tau_1 ** j * f1)
        tau = tau_1
        Vn = (4 * np.pi / 3) * (tau ** 3 * Ij[0] - 3 * tau ** 2 * Ij[1] + 3 * tau * Ij[2] - Ij[3])
        W = W + np.sqrt(np.maximum(Vn - V, 0.0)) * (xi[i - 1] if cols is None else xi[i - 1][cols]); V = Vn
        lam = lbar + 8 * np.pi * alpha * W / V
        if i >= i_min:
            h2 = a ** -3 + r * a ** -4 + lam / 3.0
            Hc = np.sqrt(np.where(h2 > 0, h2, np.nan)); g = 1 / (a * a * Hc)
            if g_prev is not None:
                Xn = X + 0.5 * (g + g_prev) * da
                for k, ak in enumerate(a_pts):
                    if a_prev < ak <= a:
                        w = (ak - a_prev) / da
                        Hp[k] = (1 - w) * H_prev + w * Hc; Xp[k] = (1 - w) * X + w * Xn
                X = Xn
            g_prev, H_prev = g, Hc
    alive &= np.isfinite(H_prev)
    return dict(a_pts=a_pts, H=Hp, X=Xp, X1=X, H2_today=H_prev ** 2, alive=alive)

def templates_from_bao(out):
    from bao_likelihood import Z, KIND
    a_pts = out["a_pts"]; T = np.empty((len(Z), out["X1"].shape[0]))
    for k, (z, kind) in enumerate(zip(Z, KIND)):
        j = int(np.argmin(np.abs(a_pts - 1 / (1 + z))))
        DM = out["X1"] - out["X"][j]; DH = 1 / out["H"][j]
        T[k] = DM if kind == "DM_over_rs" else DH if kind == "DH_over_rs" else (z * DM ** 2 * DH) ** (1 / 3)
    return T
