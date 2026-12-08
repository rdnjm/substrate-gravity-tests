"""Stage 2 of the derivation programme: can Lambda be fixed in Route B (a separate classical information field)?
Pre-registration: docs/preregistrations/prereg_derivation_stage2_routeB.md (written before this script was run),
with amendment A1 (written after the first run): C1 label "fixed by Planck naturalness", benchmark B5, units, other
EP tests. Units: l_P^2 D2 in kg^2 s m^-1 throughout (A1.3).

Source equations: Oppenheim, Sparaciari, Soda & Weller-Davies, Nat Commun 14, 7910 (2023), arXiv:2203.01982,
Appendix F (non-local continuous model, Diosi-Penrose-type kernel):
    F15  sigma_F^2 ~ l_P^2 G^2 m_N^2 N D2 / (T r_N^3)        (force noise on a body of N nuclei, mass m_N each)
    F17  lambda    ~ M^2 / (l_P^2 D2 R)                      (decoherence of mass M, radius R, separation >> R)
    F18  T sigma_a^2 N r_N^3 / G^2 >= l_P^2 D2 >= M^2 / (R lambda)
D2 in kg^2 s m^-3 (definition under Eq. F6), so l_P^2 D2 is in kg^2 s m^-1 and F17 is in 1/s.

Route B: Phi_I sourced by eps m_u I (I = atom number for D2, S/k_B for D1), own coefficient D2_I, same kernel.
    noise on a test body of mean atomic mass A_N (u):  sigma_a,I^2 = (eps/A_N)^2 * sigma_a^2[mass case, D2 -> D2_I]
    decoherence of an object with charge Q = eps m_u I:  lambda_I = Q^2 / (l_P^2 D2_I R)
EP: a separate field gives MICROSCOPE eta_B = eps^2 x_E dx (second order). Stage 1 used eta = eps dx (Route A form).

Closures (pre-registered): C0 trade-off alone; C1 Planck normalisation l_P^2 D2_I = kappa m_P^2 / c (no new parameter;
gives lambda_I = G Q^2 / (kappa hbar R), the Diosi-Penrose form); C2 universality D2_I = D2; C3 guaranteed minimum
(D2_I at its noise upper bound); C4 the ceiling itself.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import derivation_cq_route as s1          # stage 1: MICROSCOPE inputs, alloys, per_u(), objects

G, HBAR, C, M_U = 6.67430e-11, 1.054571817e-34, 299792458.0, 1.66053906660e-27
M_P = np.sqrt(HBAR * C / G)
L_P = np.sqrt(HBAR * G / C ** 3)
PLANCK_L2D2 = M_P ** 2 / C               # l_P^2 D2 at Planck normalisation, kg^2 s m^-1

# ---- Earth (bulk-Earth mass fractions, approximate; see the pre-registration) ----
EARTH = {"O": (0.297, 15.999), "Fe": (0.320, 55.845), "Si": (0.161, 28.085), "Mg": (0.154, 24.305),
         "Ni": (0.018, 58.693), "Ca": (0.017, 40.078), "Al": (0.016, 26.982), "S": (0.006, 32.06),
         "Cr": (0.005, 51.996), "Na": (0.002, 22.990)}
EARTH_SK_PER_ATOM = 1.5                  # k_B per atom, deliberately low (conservative: larger eps allowed)

# ---- interferometer objects: stage 1 inputs plus today's whole-object ceilings from 05_information_noise ----
CEIL = {"C70 (900 K)": (0.20, 4.0e-3, 1700.0), "oligoporphyrin (~28 kDa)": (0.10, 7.0e-3, 1500.0),
        "Na cluster (~170 kDa)": (0.22, 12.3e-3, 970.0)}        # delta, tau (s), assumed density (kg/m^3)
TODAY_TO_FUTURE = (6.5e-4, 1.9e-3)       # stage 1 threshold, and its like-for-like value
U_MASS = {"Janse (1e-24)": 1e-24, "Oppenheim F16 (1e-9)": 1e-9}
L_MASS = {"Oppenheim F18 (1e-40)": 1e-40, "Janse (1e-35)": 1e-35}
A_N = (28.0, 195.0)
KAPPA = (1e-2, 1.0, 1e2)
U_MASS_CONTESTED = 1e-34     # Janse et al.: atom-interferometer point, ~1 order above their 1e-35 lower bound (A1.2)

# ---- other EP tests (A1.6): (label, source, body A, body B, |mean| + 2 sigma) ----
EP_TESTS = [("MICROSCOPE Ti-Pt (Earth)", "Earth", "TiAlV", "PtRh", s1.ETA_MAX),
            ("Eot-Wash Be-Ti (Earth)", "Earth", "Be", "Ti", 0.3e-13 + 2 * 1.8e-13),
            ("Eot-Wash Be-Al (Earth)", "Earth", "Be", "Al", 0.7e-13 + 2 * 1.3e-13),
            ("Eot-Wash Be-Ti (Sun)", "Sun", "Be", "Ti", 3.1e-13 + 2 * 4.7e-13),
            ("Eot-Wash Be-Al (Sun)", "Sun", "Be", "Al", 5.2e-13 + 2 * 4.0e-13),
            ("LLR Earth-Moon (Sun)", "Sun", "Earth", "Moon", 0.8e-13 + 2 * 1.3e-13)]
PURE = {"Be": (9.0122, 9.50), "Ti": (47.867, 30.72), "Al": (26.982, 28.30)}   # A, S298 J/(mol K)
SUN = {"H": (0.73, 1.008), "He": (0.25, 4.0026), "Z": (0.02, 16.0)}
MOON = {"O": (0.43, 15.999), "Si": (0.20, 28.085), "Mg": (0.19, 24.305), "Fe": (0.10, 55.845),
        "Ca": (0.03, 40.078), "Al": (0.03, 26.982)}
PER_NUCLEUS_SK = 1.5            # k_B per atom / nucleus for Earth, Moon, Sun in D1 (deliberately low)


# ---------- the Route B scalings (one set of functions, used by the benchmarks too) ----------
def lam_dec(Q, R, l2D2):
    """F17: decoherence rate (1/s) of charge Q (kg), radius R (m), at l_P^2 D2 (kg^2 s m^-1)."""
    return Q ** 2 / (l2D2 * R)

def l2D2_lower(Q, R, lam_max):
    """F18 right-hand side: lower bound on l_P^2 D2 from a measured decoherence ceiling lam_max."""
    return Q ** 2 / (R * lam_max)

def sigma2_a(l2D2, charge_over_mass=1.0, T=1e2, N=1e26, r_N=1e-15):
    """F15 divided by m_tot^2, times (q/m)^2 for a non-mass charge: acceleration variance (m^2 s^-4)."""
    return charge_over_mass ** 2 * G ** 2 * l2D2 / (T * r_N ** 3 * N)

def l2D2_upper_info(U_mass, eps, A):
    """upper bound on l_P^2 D2_I from acceleration noise: noise scales by (eps/A)^2."""
    return U_mass * (A / eps) ** 2

def lam_planck(Q, R, kappa=1.0):
    """C1: l_P^2 D2_I = kappa m_P^2 / c in F17."""
    return lam_dec(Q, R, kappa * PLANCK_L2D2)

def x_earth(measure):
    xd2 = sum(w / A for w, A in EARTH.values())
    return xd2 if measure == "D2" else EARTH_SK_PER_ATOM * xd2

def x_body(name, measure):
    """information per u for an EP-test body or source."""
    if name in ("TiAlV", "PtRh"):
        return s1.per_u(s1.ALLOYS["TiAlV(90/6/4)" if name == "TiAlV" else "PtRh(90/10)"], measure)
    if name in PURE:
        A, S = PURE[name]
        return 1 / A if measure == "D2" else S / s1.R_GAS / A
    comp = {"Earth": EARTH, "Moon": MOON, "Sun": SUN}[name]
    xd2 = sum(w / A for w, A in comp.values())
    return xd2 if measure == "D2" else PER_NUCLEUS_SK * xd2

def eps_all_tests(measure):
    out = []
    for lab, src, a, b, eta in EP_TESTS:
        dx = abs(x_body(a, measure) - x_body(b, measure))
        xs = x_body(src, measure)
        out.append(dict(test=lab, x_source=xs, dx=dx, eta_max=eta, eps_max=np.sqrt(eta / (xs * dx))))
    return out

def eps_routeB(measure):
    x = {k: s1.per_u(a, measure) for k, a in s1.ALLOYS.items()}
    dx = abs(x["TiAlV(90/6/4)"] - x["PtRh(90/10)"])
    return np.sqrt(s1.ETA_MAX / (x_earth(measure) * dx)), s1.ETA_MAX / dx, dx


def benchmarks():
    out = {}
    # B1: charge = mass through the same functions reproduces F18's 1e-40
    out["B1"] = l2D2_lower(1e-24, 1e-9, 10.0)
    assert np.isclose(out["B1"], 1e-40, rtol=1e-12)
    assert np.isclose(lam_dec(1e-24, 1e-9, out["B1"]), 10.0, rtol=1e-12)
    # B2: Planck normalisation with Q = M is the Diosi-Penrose rate G M^2 / (hbar R)
    M, R = 2.8e-22, 4e-9
    out["B2"] = abs(lam_planck(M, R) / (G * M ** 2 / (HBAR * R)) - 1)
    assert out["B2"] < 1e-12
    # B3: eps -> 0
    assert lam_planck(0.0 * M_U * 7390, R) == 0.0 and 0.0 ** 2 * x_earth("D2") == 0.0
    # B4: C0 product lambda_I * sigma_a,I^2 independent of D2_I over 30 orders
    eps, A, Q = 1e-6, 28.0, 1e-6 * M_U * 7390
    grid = np.logspace(-45, -15, 31)
    prod = lam_dec(Q, R, grid) * sigma2_a(grid, eps / A)
    out["B4"] = np.ptp(prod) / prod.mean()
    assert out["B4"] < 1e-12
    out["F16_check"] = sigma2_a(1.0) ** -1 * (1e-7) ** 2   # l_P^2 D2 upper bound from F16 with the paper's inputs
    # B5 (A1.2): the Planck convention applied to the mass field itself
    out["B5_planck"] = PLANCK_L2D2
    out["B5_vs"] = {"Janse conservative (1e-24, primary)": 1e-24, "Oppenheim F16 as quoted (1e-9)": 1e-9,
                    "Oppenheim F16 recomputed": out["F16_check"], "Janse contested atom-interferometer (~1e-34)": U_MASS_CONTESTED}
    out["B5_pass"] = PLANCK_L2D2 <= 1e-24 and PLANCK_L2D2 >= 1e-35
    out["B5_kappa_max"] = 1e-24 / PLANCK_L2D2
    return out


def run():
    rows, notes = [], {}
    for meas in ("D2", "D1"):
        eM, eA, dx = eps_routeB(meas)
        best = min(eps_all_tests(meas), key=lambda t: t["eps_max"])
        eB = best["eps_max"]                       # A1.6: smallest eps over all EP tests
        notes[meas] = dict(x_earth=x_earth(meas), dx=dx, eps_B=eB, eps_microscope=eM, eps_test=best["test"], eps_stage1=eA)
        for name, o in s1.OBJ.items():
            delta, tau, rho = CEIL[name]
            M = o["M"] * M_U
            R = (3 * M / (4 * np.pi * rho)) ** (1 / 3)
            I = o["N"] if meas == "D2" else o["S"]
            Q = eB * M_U * I
            gam = -np.log(1 - delta) / tau
            r = dict(measure=meas, object=name, M_kg=M, R_m=R, I=I, ceiling_per_s=gam, eps_B=eB, Q_kg=Q)
            # C1 validity: Planck value inside [lower from ceiling, noise upper bound] for every A_N and U_mass
            lo = l2D2_lower(Q, R, gam)
            up = min(l2D2_upper_info(U, eB, A) for U in U_MASS.values() for A in A_N)
            r["C1_window_lo"], r["C1_window_up"] = lo, up
            r["C1_valid"] = all(lo < k * PLANCK_L2D2 < up for k in KAPPA)
            for k in KAPPA:
                r[f"C1_lam_kappa{k:g}"] = lam_planck(Q, R, k)
            r["C1_frac_best"] = lam_planck(Q, R, min(KAPPA)) / gam
            r["C1_per_unit_I_best"] = lam_planck(Q, R, min(KAPPA)) / I
            # C2 band: D2_I = D2 over the mass window
            for lk, L in L_MASS.items():
                r[f"C2_frac_hi[{lk}]"] = lam_dec(Q, R, L) / gam
            r["C2_frac_lo"] = lam_dec(Q, R, U_MASS["Janse (1e-24)"]) / gam
            # mass-field own decoherence at the mass window's lower end, vs this ceiling (side check)
            r["grav_lower_from_obj"] = l2D2_lower(M, R, gam)
            # C3: guaranteed minimum, over A_N and U_mass
            c3 = [lam_dec(Q, R, l2D2_upper_info(U, eB, A)) / gam for U in U_MASS.values() for A in A_N]
            r["C3_frac_min"], r["C3_frac_max"] = min(c3), max(c3)
            fb = r["C1_frac_best"]
            r["verdict_C1"] = ("excluded" if fb > 1 else "prediction" if fb >= TODAY_TO_FUTURE[0] else "unobservable")
            r["label_C1"] = "fixed by Planck naturalness" if r["C1_valid"] else "not fixed"
            rows.append(r)
    return rows, notes


def stage1_window(eps, A_lam=12.0, R_mass=1e11):
    return [R_mass * a ** 2 * A_lam ** 2 / eps ** 4 for a in A_N]


if __name__ == "__main__":
    import pandas as pd
    b = benchmarks()
    print("Benchmarks")
    print(f"  B1 charge = mass reproduces F18 lower bound: l_P^2 D2 >= {b['B1']:.2e} (paper 1e-40)  PASS")
    print(f"  B2 Planck normalisation = Diosi-Penrose rate: |ratio - 1| = {b['B2']:.1e}  PASS")
    print("  B3 eps -> 0 gives zero decoherence and zero EP signal  PASS")
    print(f"  B4 lambda_I * sigma_a,I^2 constant over D2_I = 1e-45..1e-15: relative spread {b['B4']:.1e}  PASS")
    print(f"  (side) F16 with the paper's inputs (sigma_a 1e-7, T 1e2, N 1e26, r_N 1e-15) gives l_P^2 D2 <= "
          f"{b['F16_check']:.1e}; the paper quotes 1e-9")
    print(f"\nPlanck normalisation l_P^2 D2 = m_P^2/c = hbar/G = {PLANCK_L2D2:.2e} kg^2 s m^-1 (units: A1.3)")
    print("\nB5 (A1.2): Planck convention applied to the mass field (Q = M)")
    for k, v in b["B5_vs"].items():
        print(f"   vs upper bound {k}: {v:.1e}  ->  Planck value {'inside' if PLANCK_L2D2 <= v else 'EXCLUDED'}"
              f" (ratio {PLANCK_L2D2 / v:.2g})")
    print(f"   B5 primary (kappa = 1 vs Janse conservative): {'PASS' if b['B5_pass'] else 'FAIL'}; "
          f"largest surviving kappa = {b['B5_kappa_max']:.2f}")
    print("\nOther equivalence-principle tests (A1.6): eps_max = sqrt(eta / (x_source * dx))")
    for meas in ("D2", "D1"):
        for t in eps_all_tests(meas):
            print(f"   [{meas}] {t['test']:28s} x_src {t['x_source']:.4f}  dx {t['dx']:.4f}  eta <= {t['eta_max']:.1e}"
                  f"  ->  eps <= {t['eps_max']:.2e}")
    for meas in ("D2", "D1"):
        best = min(eps_all_tests(meas), key=lambda t: t["eps_max"])
        print(f"   [{meas}] tightest: {best['test']} (eps <= {best['eps_max']:.2e})")
    rows, notes = run()
    for meas, n in notes.items():
        unit = "atoms/u" if meas == "D2" else "k_B/u"
        print(f"\n[{meas}] Earth x_E = {n['x_earth']:.4f} {unit}; test-mass difference {n['dx']:.4e}")
        print(f"   Route B EP bound used: eps <= {n['eps_B']:.2e} ({n['eps_test']}); MICROSCOPE alone {n['eps_microscope']:.2e}   "
              f"(stage 1 used the Route A form eta = eps dx: {n['eps_stage1']:.2e})")
        w_old, w_new = stage1_window(n["eps_stage1"]), stage1_window(n["eps_B"])
        print(f"   stage 1 window on D2_I: {np.log10(w_old[0]):.0f}-{np.log10(w_old[1]):.0f} orders as printed; "
              f"{np.log10(w_new[0]):.0f}-{np.log10(w_new[1]):.0f} with the corrected eps")
        for r in rows:
            if r["measure"] != meas:
                continue
            print(f"   {r['object']:26s} R = {r['R_m']*1e9:.2f} nm, ceiling {r['ceiling_per_s']:.1f}/s")
            print(f"      C3 HEADLINE, guaranteed minimum: fraction of ceiling {r['C3_frac_min']:.1e} .. {r['C3_frac_max']:.1e}")
            print(f"      C1 valid (Planck D2_I inside [{r['C1_window_lo']:.1e}, {r['C1_window_up']:.1e}]): "
                  f"{r['C1_valid']}; lambda_I = {r['C1_lam_kappa0.01']:.1e} / {r['C1_lam_kappa1']:.1e} / "
                  f"{r['C1_lam_kappa100']:.1e} /s (kappa 0.01/1/100)")
            print(f"      C1 fraction of ceiling (kappa 0.01) = {r['C1_frac_best']:.1e}  [{r['label_C1']}; {r['verdict_C1']}]")
            print(f"      C2 band (D2_I = D2): fraction {r['C2_frac_lo']:.1e} .. "
                  f"{r['C2_frac_hi[Janse (1e-35)]']:.1e} (Janse lower end) / "
                  f"{r['C2_frac_hi[Oppenheim F18 (1e-40)]']:.1e} (F18 lower end)")
            print(f"      (side) this object alone bounds the mass field: l_P^2 D2 >= {r['grav_lower_from_obj']:.1e}")
    pd.DataFrame(rows).to_csv("derivation_stage2_routeB.csv", index=False)     # written to the current directory
    print(f"\nthresholds: prediction if C1 fraction >= {TODAY_TO_FUTURE[0]:.1e} (like-for-like {TODAY_TO_FUTURE[1]:.1e}); "
          "excluded if > 1")
    print("C1 scaling: lambda_I = G (eps m_u I)^2 / (kappa hbar R), i.e. proportional to I^2 / R, not to I")
    print("C1 label (A1.1): 'fixed by Planck naturalness' (not derived); "
          + ("the same convention passes for gravity (B5)" if b["B5_pass"] else
             f"a convention that already fails for gravity (B5: kappa = 1 excluded; survives only for kappa <= {b['B5_kappa_max']:.2f})"))
    print("C2 (A1.4): band, not fixed (window 11-16 orders wide)")
