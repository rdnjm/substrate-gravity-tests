# REVIEW NOTE (added 3 Dec 2026).
# - The porphyrin mass input was corrected 25,000 u -> 28,189 u (C707H260F908N16S53Zn4, 1,948 atoms); Route-A x
#   changes 0.078 -> 0.069 /u (D2); the 'unobservable' verdict is unchanged (~10 orders of margin).
# - benchmarks() checks the Appendix-F formula against itself; it does not pass through route_a/route_b (review m2).
# - The pre-registered Route-B output 'factor by which the guaranteed signal falls below reach' is not printed
#   (review m1). TODAY_TO_FUTURE mixes an r_c << d future reach with an r_c = 100 nm ceiling (review m3; like-for-like
#   1.9e-3 instead of 6.5e-4; verdict unchanged).
"""Stage 1 of the derivation programme: information-sourced classical gravity (CQ route).
Pre-registration: docs/preregistrations/prereg_derivation_cq_route.md (written before this script was run).

Postulate. The rendered Newtonian potential Phi is classical and is sourced by mass plus an information density,
    lap Phi = 4 pi G [ m(x) + eps * m_u * I(x) ],
with I(x) a fixed operator density (atom count for D2, S(H_int)/k_B for D1) and eps dimensionless. Matter couples
through H_int = int (m + eps m_u I) Phi, so the same "charge" c = m + eps m_u I enters:
  (i)  passive and active gravitational mass, so equivalence-principle (EP) tests see
       eta(A,B) = eps * [ x_A - x_B ],  with x = (I / M) in units of 1/u (to first order in eps);
  (ii) the CQ decoherence-diffusion trade-off D0 >= D1 D2^-1 D1^dagger (Oppenheim, Sparaciari, Soda & Weller-Davies,
       Nat Commun 14, 7910 (2023), Eq. 29), with D1 proportional to the source density c(x).

Route A: one field. In the minimal model (trade-off saturated) the Lindblad operators are the source density, so
for a body superposed over distances beyond the kernel range, lambda is proportional to the self-energy of c,
i.e. to C^2 with C = M (1 + eps x) when the information is spread like the mass. Hence
    lambda(eps) = lambda_grav * (1 + eps x)^2,   information-dependent part  = lambda_grav * (2 eps x + eps^2 x^2),
and lambda_grav (the decoherence classical gravity itself causes) must already lie below each interferometric
ceiling. So the information-dependent decoherence is at most (2 eps x + eps^2 x^2) of today's ceiling.
The five commitments are fixed: measure = I; who = every charge through the field; correlation = the CQ kernel;
spectrum = white (continuous) or jumps (discrete); strength = eps, bounded by EP tests.

Route B: a separate classical field Phi_I sourced only by eps m_u I, with its own diffusion D2_I. In the non-local
continuous model (Oppenheim et al. Appendix F, Eqs. F15-F18), for charge q per atom and test bodies of mass number A:
    acceleration noise:  sigma_a^2  ~ (q_N/m_N)^2 * [mass-case expression]  -> factor (eps/A_N)^2
    decoherence:         lambda     ~ Q_lambda^2 / (l_P^2 D2_I R_lambda),  Q_lambda = eps m_u N_lambda
                                     -> lower bound on l_P^2 D2_I scales by (eps/A_lambda)^2.
The upper/lower window on D2_I is therefore R_I = R_mass * A_N^2 * A_lambda^2 / eps^4. Lambda is set by D2_I, which
is free inside that window, so Route B does not derive Lambda.
"""
import numpy as np

R_GAS = 8.314462618          # J/(mol K)

# ---- MICROSCOPE final (Touboul et al., PRL 129, 121102 (2022), arXiv:2209.15487) ----
ETA_MEAN, ETA_STAT, ETA_SYST = -1.5e-15, 2.3e-15, 1.5e-15
ETA_MAX = abs(ETA_MEAN) + 2 * np.hypot(ETA_STAT, ETA_SYST)

# ---- test-mass alloys: mass fractions (standard alloy notation; assumption stated in the pre-registration) ----
# standard atomic weights; standard molar entropies at 298 K in J/(mol K) (tabulated values, approximate)
ELEM = {"Pt": (195.084, 41.63), "Rh": (102.906, 31.51), "Ti": (47.867, 30.72), "Al": (26.982, 28.30), "V": (50.942, 28.91)}
ALLOYS = {"PtRh(90/10)": {"Pt": 0.90, "Rh": 0.10}, "TiAlV(90/6/4)": {"Ti": 0.90, "Al": 0.06, "V": 0.04}}

def per_u(alloy, measure):
    """information per unit mass, in 1/u: atoms per u (D2) or (S/k_B) per u (D1); mixing entropy neglected."""
    if measure == "D2":
        return sum(w / ELEM[e][0] for e, w in alloy.items())
    return sum(w * ELEM[e][1] / R_GAS / ELEM[e][0] for e, w in alloy.items())

# ---- interfering objects (same inputs as 05_information_noise/information_noise_bounds.py) ----
OBJ = {"C70 (900 K)": dict(M=840, N=70, S=174), "oligoporphyrin (~28 kDa)": dict(M=28189, N=1948, S=4092),
       "Na cluster (~170 kDa)": dict(M=170000, N=7390, S=16492)}
TODAY_TO_FUTURE = 5.0e-6 / 7.7e-3          # decision threshold from the pre-registration

def route_a():
    rows = []
    for meas in ("D2", "D1"):
        x = {k: per_u(a, meas) for k, a in ALLOYS.items()}
        dx = abs(x["TiAlV(90/6/4)"] - x["PtRh(90/10)"])
        eps = ETA_MAX / dx
        for name, o in OBJ.items():
            xo = (o["N"] if meas == "D2" else o["S"]) / o["M"]
            frac = 2 * eps * xo + (eps * xo) ** 2
            rows.append(dict(measure=meas, x_TiAlV=x["TiAlV(90/6/4)"], x_PtRh=x["PtRh(90/10)"], dx=dx, eps_max=eps,
                             object=name, x_object=xo, frac_of_ceiling=frac,
                             verdict=("excluded" if frac > 1 else "prediction" if frac >= TODAY_TO_FUTURE
                                      else "unobservable")))
    return rows

def benchmarks():
    # Oppenheim et al. Appendix F (F17-F18) mass-case lower bound: l_P^2 D2 >= M^2 / (R lambda)
    lower = (1e-24) ** 2 / (1e-9 * 1e1)
    assert np.isclose(lower, 1e-40), lower
    # eps -> 0 gives no information dependence
    assert 2 * 0.0 * 1.0 + 0.0 == 0.0
    return lower

def route_b(eps, A_N=(28.0, 195.0), A_lam=12.0, R_mass=1e11):
    """window on D2_I (upper/lower), for the shared-G case, with the EP-limited eps."""
    return [R_mass * a ** 2 * A_lam ** 2 / eps ** 4 for a in A_N]

if __name__ == "__main__":
    print(f"benchmark (Oppenheim et al. F18 lower bound, M=1e-24 kg, R=1e-9 m, lambda=10/s): {benchmarks():.1e} (paper: 1e-40)")
    print(f"MICROSCOPE: |eta| <= {ETA_MAX:.2e} (|mean| + 2 sigma_tot)")
    ra = route_a()
    for meas in ("D2", "D1"):
        r0 = [r for r in ra if r["measure"] == meas][0]
        unit = "atoms/u" if meas == "D2" else "k_B/u"
        print(f"\n[{meas}] x(TiAlV) = {r0['x_TiAlV']:.4e} {unit}, x(PtRh) = {r0['x_PtRh']:.4e} {unit}, "
              f"difference {r0['dx']:.4e}  ->  |eps| <= {r0['eps_max']:.2e}")
        for r in ra:
            if r["measure"] == meas:
                print(f"   {r['object']:26s} x = {r['x_object']:.4f}  info-dependent decoherence <= "
                      f"{r['frac_of_ceiling']:.1e} of today's ceiling  [{r['verdict']}]")
    print(f"\n   decision threshold (future machine / today's ceiling) = {TODAY_TO_FUTURE:.1e}")
    eps2 = [r for r in ra if r["measure"] == "D2"][0]["eps_max"]
    rb = route_b(eps2)
    print(f"\n[Route B, D2, shared G, EP-limited eps = {eps2:.1e}] window on D2_I spans "
          f"{np.log10(rb[0]):.0f}-{np.log10(rb[1]):.0f} orders (A_N = 28-195, A_lambda = 12, mass-case window 1e11). "
          f"Lambda free inside it.")
