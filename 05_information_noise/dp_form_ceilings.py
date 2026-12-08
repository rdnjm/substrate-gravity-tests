"""Information-dependent decoherence in the form classical-quantum gravity gives (added 4 Dec 2026).

06_derivation/ stage 2 (Route B, non-local continuous CQ model) shows that a separate classical information field
gives a Diosi-Penrose-type rate, not the linear Gamma = Lambda * I of information_noise_bounds.py:
    lambda_I = g * G (m_u I)^2 / (hbar R),     g = eps^2 / kappa,
for a superposition separated by more than the object radius R (true here: grating periods 133-991 nm, R < 5 nm).
eps is the information-charge coupling (EP bound: eps <= 3.4e-6 for D2, 1.5e-6 for D1, MICROSCOPE);
kappa is the normalisation of the field's diffusion coefficient in Planck units (free; Planck naturalness
means kappa ~ 1, which already fails for gravity's own field, see 06_derivation/README.md).
This script restates the interferometric ceilings for this form: an upper bound on g per experiment, compared with
what the EP bound gives for kappa >= 1e-2, and a forecast for heavier superpositions. The linear-model results in
information_noise_bounds.py are unchanged and refer to a different (un-derived) model.
"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
from information_noise_bounds import EXP, s_modes

G, HBAR, M_U = 6.67430e-11, 1.054571817e-34, 1.66053906660e-27
DENSITY = {"c70": 1700.0, "porph": 1500.0, "na": 970.0}             # kg m^-3, assumed (as in 06_derivation stage 2)
EPS_EP = {"D2": 3.36e-6, "D1": 1.52e-6}                              # 06_derivation/derivation_stage2_routeB_output.txt
KAPPA_MIN = 1e-2


def g_ceiling(gamma, I, R):
    """upper bound on g from lambda_I <= gamma."""
    return gamma * HBAR * R / (G * (M_U * I) ** 2)


def lam(g, I, R):
    return g * G * (M_U * I) ** 2 / (HBAR * R)


if __name__ == "__main__":
    import pandas as pd
    rows = []
    for e in EXP:
        S, _ = s_modes(e["freqs"], e["T"])
        gamma = -np.log(1 - e["delta"]) / e["tau"]
        M = e["mass"] * M_U
        R = (3 * M / (4 * np.pi * DENSITY[e["key"]])) ** (1 / 3)
        for meas, I in (("D2", e["N"]), ("D1", S)):
            g_ep = EPS_EP[meas] ** 2 / KAPPA_MIN
            rows.append(dict(experiment=e["name"].replace("\n", " "), measure=meas, I=I, R_nm=R * 1e9, ceiling_per_s=gamma,
                             g_max_interferometer=g_ceiling(gamma, I, R), g_max_EP_kappa_min=g_ep,
                             lam_at_EP=lam(g_ep, I, R), frac_of_ceiling_at_EP=lam(g_ep, I, R) / gamma))
    df = pd.DataFrame(rows)
    df.to_csv("dp_form_ceilings.csv", index=False)
    pd.set_option("display.width", 220)
    print("I^2/R form: lambda_I = g G (m_u I)^2 / (hbar R), g = eps^2/kappa\n")
    print(df.to_string(index=False, float_format=lambda x: f"{x:.2e}"))
    best = df.loc[df.groupby("measure").g_max_interferometer.idxmin()]
    for _, r in best.iterrows():
        print(f"\n[{r.measure}] tightest interferometric bound: g <= {r.g_max_interferometer:.1e} ({r.experiment}); "
              f"EP with kappa >= {KAPPA_MIN:g}: g <= {r.g_max_EP_kappa_min:.1e} "
              f"(EP tighter by {r.g_max_interferometer / r.g_max_EP_kappa_min:.0e})")
    print("\nForecast: what coherence time would see the EP-allowed rate (D2, x = I m_u / M = 1/A, kappa = 1e-2)?")
    for lab, M, A, rho in [("MAQRO-class 1e10 u silica", 1e10 * M_U, 20.0, 2200.0),
                           ("BMV-class 1e-14 kg diamond", 1e-14, 12.0, 3500.0),
                           ("mg-scale 1e-6 kg osmium sphere", 1e-6, 190.2, 22600.0)]:
        R = (3 * M / (4 * np.pi * rho)) ** (1 / 3)
        I = M / (A * M_U)
        l = lam(EPS_EP["D2"] ** 2 / KAPPA_MIN, I, R)
        print(f"   {lab}: R = {R:.1e} m, lambda_I = {l:.1e} /s -> coherence time ~ {1 / l:.1e} s "
              f"(superposition separation must exceed R)")
