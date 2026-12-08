"""Stage 2, discrete (ultra-local) CQ model, Route B. Pre-registration:
docs/preregistrations/prereg_derivation_stage2_discrete.md (written before this script was run).

Oppenheim et al., Nat Commun 14, 7910 (2023), Appendix F: F13-F14 and E10. With x = l_P^3 D2 / m_P (kg s):
    mass field:  sigma_a^2 ~ G^2 m_N x / (T N r_N^4)   (F13),    lambda ~ M / x   (E10 + trade-off, F14)
    info field:  diffusion density follows the information charge q(x) = eps m_u I(x) (assumption, pre-registered):
                 sigma_a,I^2 = (eps/A_N)^3 * [mass expression, x -> x_I],   lambda_I ~ Q / x_I,  Q = eps m_u I
Planck naturalness: the only combination of hbar, G, c with units kg s is hbar / c^2 = m_P t_P.
Imports stage 2 (continuous) for EP bounds, objects and ceilings.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import derivation_stage2_routeB as c2          # continuous stage 2: eps_all_tests, CEIL, constants
import derivation_cq_route as s1

HBAR, C, G, M_U = c2.HBAR, c2.C, c2.G, c2.M_U
PLANCK_X = HBAR / C ** 2                       # kg s
U_MASS = {"Janse Eq. 4 (1e-16)": 1e-16, "Oppenheim F14 (1e-1)": 1e-1}
L_MASS = {"Janse Eq. 4 (1e-25)": 1e-25, "Oppenheim F14 (1e-25)": 1e-25}
A_N = (28.0, 195.0)
KAPPA = (1e-2, 1.0, 1e2)


def lam_dec(Q, x):
    """decoherence rate (1/s) for charge Q (kg) at x = l_P^3 D2 / m_P (kg s)."""
    return Q / x

def x_lower(Q, lam_max):
    return Q / lam_max

def sigma2_a(x, charge_over_mass=1.0, m_N=1.66e-27 * 28, T=1e2, N=1e26, r_N=1e-15):
    """F13 form: acceleration variance for the mass field, times (q/m)^3 for the information field."""
    return charge_over_mass ** 3 * G ** 2 * m_N * x / (T * N * r_N ** 4)

def x_upper_info(U_mass, eps, A):
    return U_mass * (A / eps) ** 3


def benchmarks():
    out = {}
    out["B1"] = x_lower(1e-24, 10.0); assert np.isclose(out["B1"], 1e-25, rtol=1e-12)
    assert lam_dec(0.0, 1e-30) == 0.0
    grid = np.logspace(-60, -30, 31); eps, A, Q = 1e-6, 28.0, 1e-6 * M_U * 7390
    prod = lam_dec(Q, grid) * sigma2_a(grid, eps / A)
    out["B4"] = np.ptp(prod) / prod.mean(); assert out["B4"] < 1e-12
    out["B5"] = {k: (PLANCK_X <= v and PLANCK_X >= 1e-25, PLANCK_X / v) for k, v in U_MASS.items()}
    out["B5_lower_ratio"] = PLANCK_X / 1e-25
    return out


def janse_eq1_side_check():
    """Janse et al. Eq. 1: x <= FOM r_N^4 / (m_N G^2), for the best direct experiment of Table I (Gisler '22, Si3N4)."""
    fom, A = 2.98e-1, 140.28 / 7
    m_N = A * M_U
    return {f"r_N = {r:.2f} fm": fom * (r * 1e-15) ** 4 / (m_N * G ** 2) for r in (1.0, 1.2 * A ** (1 / 3))}


def run():
    rows = []
    for meas in ("D2", "D1"):
        eps = min(c2.eps_all_tests(meas), key=lambda t: t["eps_max"])["eps_max"]
        for name, o in s1.OBJ.items():
            delta, tau, _ = c2.CEIL[name]
            gam = -np.log(1 - delta) / tau
            I = o["N"] if meas == "D2" else o["S"]
            Q = eps * M_U * I
            lo = x_lower(Q, gam)
            up = min(x_upper_info(U, eps, A) for U in U_MASS.values() for A in A_N)
            r = dict(measure=meas, object=name, eps=eps, Q_kg=Q, ceiling_per_s=gam, x_lower=lo, x_upper=up)
            for k in KAPPA:
                r[f"C1_frac_kappa{k:g}"] = lam_dec(Q, k * PLANCK_X) / gam
            r["C1_valid"] = all(lo < k * PLANCK_X < up for k in KAPPA)
            r["C1_label"] = ("fixed by Planck naturalness" if r["C1_valid"] else
                             "excluded by interferometers" if max(KAPPA) * PLANCK_X < lo else "not fixed")
            r["C1_eps_needed"] = eps * gam / lam_dec(Q, max(KAPPA) * PLANCK_X)   # eps at which kappa=100 meets the ceiling
            r["C2_frac_hi"] = lam_dec(Q, 1e-25) / gam
            r["C2_frac_lo_janse"] = lam_dec(Q, 1e-16) / gam
            r["C2_frac_lo_opp"] = lam_dec(Q, 1e-1) / gam
            c3 = [lam_dec(Q, x_upper_info(U, eps, A)) / gam for U in U_MASS.values() for A in A_N]
            r["C3_frac_min"], r["C3_frac_max"] = min(c3), max(c3)
            fmin = r["C1_frac_kappa100"]
            r["verdict_C1"] = "excluded" if fmin > 1 else "prediction" if fmin >= 6.5e-4 else "unobservable"
            rows.append(r)
    return rows


if __name__ == "__main__":
    import pandas as pd
    b = benchmarks()
    print("Benchmarks")
    print(f"  B1 Q = M = 1e-24 kg, lambda = 10/s: x >= {b['B1']:.1e} kg s (F14: 1e-25)  PASS")
    print("  B3 eps -> 0 gives zero  PASS")
    print(f"  B4 lambda_I * sigma_a,I^2 constant over x_I = 1e-60..1e-30: relative spread {b['B4']:.1e}  PASS")
    print(f"\nPlanck value x = hbar/c^2 = {PLANCK_X:.2e} kg s")
    print("B5: Planck convention for the mass field against the discrete window")
    for k, (ok, ratio) in b["B5"].items():
        print(f"   upper {k}: Planck/upper = {ratio:.1e}; lower bound 1e-25: Planck/lower = {b['B5_lower_ratio']:.1e}"
              f"  ->  {'PASS' if ok else 'FAIL (below the decoherence lower bound)'}")
    print(f"   i.e. Planck-normalised discrete CQ gravity would decohere a 1e-24 kg mass at {1e-24 / PLANCK_X:.1e} /s")
    print("(side) Janse Eq. 1 from Table I (Gisler '22):",
          ", ".join(f"{k}: x <= {v:.1e}" for k, v in janse_eq1_side_check().items()), "(Janse quote 1e-16)")
    rows = run()
    for meas in ("D2", "D1"):
        print(f"\n[{meas}] eps <= {rows[0 if meas == 'D2' else 3]['eps']:.2e}")
        for r in rows:
            if r["measure"] != meas:
                continue
            print(f"   {r['object']:26s} ceiling {r['ceiling_per_s']:.1f}/s; allowed x_I in [{r['x_lower']:.1e}, {r['x_upper']:.1e}]")
            print(f"      C3 HEADLINE guaranteed minimum: fraction {r['C3_frac_min']:.1e} .. {r['C3_frac_max']:.1e}")
            print(f"      C1 (kappa 0.01 / 1 / 100): fraction {r['C1_frac_kappa0.01']:.1e} / {r['C1_frac_kappa1']:.1e} / "
                  f"{r['C1_frac_kappa100']:.1e}  [{r['C1_label']}; {r['verdict_C1']}]; "
                  f"kappa = 100 would need eps <= {r['C1_eps_needed']:.1e}")
            print(f"      C2 band: fraction {r['C2_frac_lo_janse']:.1e} (Janse upper) / {r['C2_frac_lo_opp']:.1e} (Oppenheim upper)"
                  f" .. {r['C2_frac_hi']:.1e} (lower edge 1e-25)")
    pd.DataFrame(rows).to_csv("derivation_stage2_discrete.csv", index=False)
