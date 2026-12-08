"""Speed change of the long-range substrate model (model B) at small momentum, and the grain size it allows.

Dispersion (infinite ring, same model as 02_entanglement_equilibrium/long_range):
    eps(k) = 2 | sum_r J_r (1 - e^{ikr}) |,   J_1 = 1, J_r = lam r^-alpha (r >= 2),
evaluated exactly with polylogarithms: sum_{r>=2} r^-alpha (1 - e^{ikr}) = (zeta(alpha) - 1) - (Li_alpha(e^{ik}) - e^{ik}).
v0 = 2 sum_r r J_r = 2 [1 + lam (zeta(alpha-1) - 1)] (alpha > 2).

Group-velocity shift: dv/v0 = -kappa k^n, fitted on k = 1e-6..1e-4 (k in units of 1/a).
Analytic check at alpha = 3: sum_{r>=1} sin(kr)/r^3 = pi^2 k/6 - pi k^2/4 + k^3/12 (0 <= k <= 2 pi), so
    eps = v0 k - (lam pi/2) k^2 + O(k^3 log k)  ->  n = 1, kappa_group = lam pi / v0.
Nearest-neighbour check (lam = 0): v = v0 cos(k/2), kappa = 1/8, n = 2.

Time of flight (LHAASO convention): E^2 = p^2 c^2 [1 - (E/E_QG,n)^n], v_g = c [1 - (n+1)/2 (E/E_QG,n)^n].
Matching kappa (E a / hbar c)^n = (n+1)/2 (E/E_QG,n)^n gives a_max = hbar c [(n+1)/(2 kappa)]^(1/n) / E_QG,n.
LHAASO GRB 221009A (arXiv:2402.06009): E_QG,1 > 10 E_Pl, E_QG,2 > 6e-8 E_Pl (95% CL, subluminal).
For non-integer n there is no published bound. INDICATIVE ONLY: the two published bounds give the same speed shift
|dv/c| = d* at E* (the energy where they coincide), so a_max ~ (hbar c / E*) (d*/kappa)^(1/n).
"""
import mpmath as mp
import numpy as np

HBARC, EPL, LP = 1.9733e-16, 1.22e19, 1.616e-35       # GeV m, GeV, m
E1, E2 = 10 * EPL, 6e-8 * EPL

def eps(k, lam, alpha):
    z = mp.e ** (1j * k)
    s = ((mp.zeta(alpha) - 1) - (mp.polylog(alpha, z) - z)) if lam else 0
    return 2 * abs((1 - z) + lam * s)

def vgroup(k, lam, alpha):
    return mp.diff(lambda q: eps(q, lam, alpha), k)

def fit(lam, alpha):
    mp.mp.dps = 40
    v0 = 2 * (1 + lam * (mp.zeta(alpha - 1) - 1)) if lam else mp.mpf(2)
    ks = [mp.mpf(10) ** e for e in np.linspace(-6, -4, 9)]
    dv = [-(vgroup(k, lam, alpha) / v0 - 1) for k in ks]
    x = np.log([float(k) for k in ks]); y = np.log([float(d) for d in dv])
    n, lk = np.polyfit(x, y, 1)
    return float(v0), n, float(np.exp(lk))

def a_max_integer(n, kappa, EQG):
    return HBARC * ((n + 1) / (2 * kappa)) ** (1 / n) / EQG

if __name__ == "__main__":
    v0, n, kap = fit(0, 3)
    print(f"benchmark nearest-neighbour: n = {n:.4f} (exact 2), kappa = {kap:.5f} (exact 0.125); "
          f"a_max from n=2 bound = {a_max_integer(2, kap, E2):.3e} m (grain_bounds.py: 9.34e-28)")
    for lam in (0.25, 0.5):
        v0, n, kap = fit(lam, 3)
        print(f"benchmark alpha = 3, lam = {lam}: n = {n:.4f} (exact 1), kappa = {kap:.5f} (analytic lam pi/v0 = {lam*np.pi/v0:.5f})")
    Estar = E2 ** 2 / (1.5 * E1); dstar = Estar / E1
    print(f"\nLHAASO bounds coincide at E* = {Estar:.2e} GeV, |dv/c| = {dstar:.1e}")
    print("\n alpha  lam    v0     n(fit)  kappa     a_max (m)     a_max/l_P   basis")
    for alpha in (3.0, 3.25, 3.5, 3.75, 4.5):
        for lam in (0.25, 0.5):
            v0, n, kap = fit(lam, alpha)
            if abs(n - 1) < 0.02:
                a, basis = a_max_integer(1, kap, E1), "published n=1"
            elif abs(n - 2) < 0.05:
                a, basis = a_max_integer(2, kap, E2), "published n=2"
            else:
                a, basis = (HBARC / Estar) * (dstar / kap) ** (1 / n), "indicative (n non-integer)"
            print(f" {alpha:4.2f}  {lam:4.2f}  {v0:6.3f}  {n:6.3f}  {kap:8.4f}  {a:11.2e}  {a/LP:11.2e}   {basis}")
