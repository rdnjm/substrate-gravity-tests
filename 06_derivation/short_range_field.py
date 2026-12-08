"""Short-range information field (stage 1 assumption 1), added 4 Dec 2026.

A separate classical information field with Yukawa range lambda_Y escapes EP tests below their range. In the
non-local continuous CQ model of stage 2 (Route B), two things do not depend on lambda_Y as long as it is much longer
than a nucleus and than the interfering object (R ~ 1-5 nm):
  - the acceleration-noise bound, set by nuclear-scale self terms (Oppenheim et al. F15): U_I = U_mass (A_N/eps)^2;
  - the decoherence of an object superposed over more than R, set by its self energy (F17): lambda_I = Q^2/(l_P^2 D2_I R).
So the stage 2 scalings hold with eps no longer bounded by MICROSCOPE: C3 (guaranteed minimum) grows as eps^4, C1
(Planck naturalness) as eps^2. This script finds the eps at which each reaches (a) today's interferometer ceiling and
(b) the stage 1 'worth testing' threshold, and converts eps to a Yukawa strength relative to gravity for test bodies
of a given material: alpha = eps^2 x_A x_B, x = atoms per u (D2) [the information-charge-to-mass ratio].
Compare with force tests: |alpha| <= 1 is excluded only for lambda_Y > 38.6 um (Lee et al., PRL 124, 101101 (2020));
at shorter range the published limits weaken steeply (Casimir-range experiments; read alpha from their curves).
Order of magnitude, like Appendix F. Lambda (via D2_I) is still not derived; this only maps where the branch can live.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import derivation_stage2_routeB as c2
import derivation_cq_route as s1

M_U = c2.M_U
EPS_REF = 3.36e-6            # MICROSCOPE, D2 (derivation_stage2_routeB_output.txt)
MATERIALS = {"Au": 196.97, "W": 183.84, "Si": 28.09}
THRESH = {"today's ceiling": 1.0, "worth testing (6.5e-4)": 6.5e-4}


def fractions(eps, name, kappa=1e-2, U_mass=1e-24, A=195.0):
    """C3 (largest guaranteed value over the stage 2 range: A_N = 195, U_mass = 1e-24 gives the smallest U_I... here
    we take the most conservative, i.e. smallest guaranteed signal: largest U_I) and C1 fractions of today's ceiling."""
    delta, tau, rho = c2.CEIL[name]
    o = s1.OBJ[name]
    gam = -np.log(1 - delta) / tau
    M = o["M"] * M_U
    R = (3 * M / (4 * np.pi * rho)) ** (1 / 3)
    Q = eps * M_U * o["N"]
    c3 = c2.lam_dec(Q, R, c2.l2D2_upper_info(U_mass, eps, A)) / gam
    c1 = c2.lam_planck(Q, R, kappa) / gam
    return c3, c1


def eps_at(target, which, name, **kw):
    lo, hi = np.log10(EPS_REF), 12.0
    f = lambda le: np.log10(fractions(10 ** le, name, **kw)[0 if which == "C3" else 1]) - np.log10(target)
    if f(lo) > 0:
        return EPS_REF
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if f(mid) > 0: hi = mid
        else: lo = mid
    return 10 ** hi


if __name__ == "__main__":
    print("Check at eps = MICROSCOPE bound (must match stage 2):")
    for name in s1.OBJ:
        c3, c1 = fractions(EPS_REF, name)
        print(f"   {name:26s} C3 (A_N = 195, U = 1e-24) {c3:.1e}   C1 (kappa 0.01) {c1:.1e}")
    rows = []
    for name in s1.OBJ:
        for which, kw in (("C3", dict(U_mass=1e-24, A=195.0)), ("C3", dict(U_mass=1e-9, A=195.0)), ("C1", dict(kappa=1e-2)), ("C1", dict(kappa=1.0))):
            for tl, t in THRESH.items():
                e = eps_at(t, which, name, **kw)
                r = dict(object=name, closure=which, setting=str(kw), threshold=tl, eps=e)
                for m, A in MATERIALS.items():
                    r[f"alpha_{m}"] = e ** 2 / A ** 2
                rows.append(r)
    import pandas as pd
    df = pd.DataFrame(rows); df.to_csv("short_range_field.csv", index=False)
    pd.set_option("display.width", 220)
    print("\neps (and Yukawa strength alpha relative to gravity, same-material test bodies) at which the information")
    print("decoherence reaches each threshold; D2 measure; valid for lambda_Y >> object radius (nm):\n")
    print(df.to_string(index=False, float_format=lambda x: f"{x:.1e}"))
    na = df[(df.object == "Na cluster (~170 kDa)") & (df.threshold == "today's ceiling")]
    print("\nNa cluster, today's ceiling:")
    for _, r in na.iterrows():
        print(f"   {r.closure} {r.setting}: eps = {r.eps:.1e}, alpha(Au-Au) = {r.alpha_Au:.1e}")
    print("Force tests: alpha <= 1 for lambda_Y > 38.6 um (Lee et al. 2020), so these eps are excluded there; "
          "whether they are allowed below ~10 um depends on Casimir-range exclusion curves (not digitised here).")
