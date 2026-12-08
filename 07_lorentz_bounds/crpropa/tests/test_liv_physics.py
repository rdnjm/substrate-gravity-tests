"""Unit checks of liv_physics (no CRPropa needed). Exit code 1 on failure.
    python tests/test_liv_physics.py
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np
import liv_physics as L

fails = []


def check(name, cond, info=""):
    print(f"[{'ok' if cond else 'FAIL'}] {name} {info}")
    if not cond:
        fails.append(name)


# 1. thresholds reproduce the stored constants and the handoff's p_VC
ts = L.threshold_scan()
for k in ("pion", "gamma", "ee", "egamma"):
    check(f"threshold {k}", abs(ts[k][0] - L.LOG_ETH_LP[k]) < 2e-3 and abs(ts[k][1] - L.Y_THR[k]) < 2e-3,
          f"{ts[k][0]:.4f} vs {L.LOG_ETH_LP[k]}")
check("p_VC = 10^19.674 (handoff)", abs(ts["pion"][0] - 19.674) < 2e-3)
check("charged-pion threshold ~ neutral", abs(ts["pion_charged"][0] - ts["pion"][0]) < 2e-3)

# 2. cooling conserves energy and ends below every open threshold
for E, la, fl in [(1e21, 0.0, {}), (1e23, -3.0, {}), (5e20, 1.0, dict(ee_branch=0.5)),
                  (1e22, 0.0, dict(gamma=False, ee=False, egamma=False))]:
    Ef, ph, lost = L.cool_nucleon(E, la, fl)
    tot = Ef + sum(e * w for e, w in ph) + lost
    check(f"cooling E={E:.0e} log_a={la} {fl}", abs(tot / E - 1) < 1e-12 and Ef <= L.min_open_threshold(la, fl) * (1 + 1e-12))

# 3. pair rate vs an independent log-t quadrature (CMB, with and without LIV)
from scipy import integrate
bw = L.BWIntegrals()


def direct(E, la):
    D = float(L.pair_delta(E, la)); s0 = 4 * L.ME_EV ** 2
    eth = (s0 + D) / (4 * E)

    def inner(le):
        e = np.exp(le); X = 4 * E * e - D
        if X <= s0:
            return 0.0
        g = lambda lt: (lambda t: t * (t + D) * L.bw_sigma(t * (1 + 1e-14))[0])(np.exp(lt))
        v, _ = integrate.quad(g, np.log(s0), np.log(X), limit=400, epsrel=1e-9)
        return L.cmb_dn_deps(e) * e / (8 * E ** 2 * e ** 2) * v
    return integrate.quad(inner, np.log(eth), np.log(max(eth * 1e3, 0.05)), limit=800, epsrel=1e-8)[0]


import warnings
warnings.simplefilter("ignore")
for E, la in [(2e15, None), (1e19, None), (3e18, 0.0), (1e20, -3.0)]:
    r1 = L.pair_rate(np.array([E]), L.cmb_dn_deps, 0.0, la, bw)[0]
    r2 = direct(E, la)
    check(f"pair rate E={E:.0e} log_a={la}", abs(r1 / r2 - 1) < 0.01, f"ratio {r1 / r2:.4f}")
lam = 1 / L.pair_rate(np.array([2e15]), L.cmb_dn_deps, 0.0, None, bw)[0] / 3.0857e19
check("LI CMB attenuation length at 2e15 eV in 5-10 kpc", 5 < lam < 10, f"{lam:.2f} kpc")

# pair-production threshold shift, mode "asym": closed form vs brute-force minimum over the e+e- split
yy = np.linspace(1e-7, 0.5, 400001)
for E, la in [(10 ** 17.0, 0.0), (10 ** 17.4, 0.0), (10 ** 19.5, 0.0), (10 ** 20.0, -4.0)]:
    xi = L.XI_LP * 10 ** (2 * la)
    rhs = L.ME_EV ** 2 / (yy * (1 - yy)) + xi * E ** 4 * (L.S["gamma"] - L.S["e"] * (yy ** 3 + (1 - yy) ** 3))
    db = rhs.min() - 4 * L.ME_EV ** 2
    da = float(L.pair_delta(E, la, "asym"))
    check(f"asym pair threshold E={E:.1e} log_a={la}", abs(da / db - 1) < 1e-3, f"ratio {da / db:.5f}")
    check(f"asym <= sym at E={E:.1e}", da <= float(L.pair_delta(E, la, "sym")) * (1 + 1e-12))
r_ = float(L.pair_delta(1e21, 0.0, "asym") / L.pair_delta(1e21, 0.0, "sym"))
check("asym/sym -> (S_g - S_e)/(S_g - S_e/4) at high E", abs(r_ / ((L.S["gamma"] - L.S["e"]) / (L.S["gamma"] - L.S["e"] / 4)) - 1) < 0.01,
      f"{r_:.4f}")

print("ALL OK" if not fails else f"FAILED: {fails}")
sys.exit(1 if fails else 0)
