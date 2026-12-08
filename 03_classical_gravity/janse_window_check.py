"""Check of Janse et al., Phys. Rev. Research 6, 033076 (2024), arXiv:2403.08912, Eq. 5 (non-local continuous window
10^-24 >= l_P^2 D2 >= 10^-35), recomputed from their own Table I (added 4 Dec 2026).

Their Eq. 2 (= Oppenheim et al. F16):  l_P^2 D2 <= FOM * r_N^3 / G^2,  FOM = S_a N  (Table I, m^2 s^-3, SI).
FOM [m^2 s^-3] * r_N^3 [m^3] / G^2 [m^6 kg^-2 s^-4] = kg^2 s m^-1, the units of m_P^2 / c = hbar / G.
r_N is the nuclear radius; Oppenheim et al. use 1e-15 m. The physical radius is about 1.2 fm * A^(1/3) (3-7 fm here).
Lower bound: Oppenheim et al. F18, l_P^2 D2 >= M^2 / (R lambda). Janse et al. do not derive their 1e-35; their text
cites Fein et al. 2019 (> 25 kDa, lambda = 1/tau = 133 Hz) as an updated decoherence input.
Rows: the experiments plotted in their Fig. 1 at the best figures of merit (closed markers = direct measurements;
open = differential or atom-interferometer, whose use they question), plus Cavendish.
"""
import numpy as np

G, HBAR, M_U = 6.67430e-11, 1.054571817e-34, 1.66053906660e-27
PLANCK = HBAR / G                                   # m_P^2 / c in kg^2 s m^-1

# experiment, material, FOM (m^2 s^-3, Table I), contested (open marker in Fig. 1)
ROWS = [("Asenbaum '17", "Rb", 2.41e-11, True), ("Biedermann '15", "Cs", 1.70e-7, True),
        ("Armano '18 (LISA Pathfinder)", "Au", 1.78e-5, True), ("Hamilton '15", "Cs", 6.93, True),
        ("Gisler '22", "Si3N4", 2.98e-1, False), ("Seis '22", "Si3N4", 8.46e-1, False),
        ("Martynov '16 (LIGO)", "SiO2", 1.85, False), ("Fogliano '21", "SiC", 3.01, False),
        ("Fuchs '24", "Nd2Fe14B", 5.92, False), ("Mamin '01", "Si", 2.11e1, False),
        ("Cavendish 1798", "Pb", 1.0e14, False)]
A_MEAN = {"Rb": 85.47, "Cs": 132.9, "Au": 197.0, "Si3N4": 140.28 / 7, "SiO2": 60.08 / 3, "SiC": 40.10 / 2,
          "Nd2Fe14B": 1081.1 / 17, "Si": 28.09, "Pb": 207.2}


def upper(fom, r_n):
    return fom * r_n ** 3 / G ** 2


def lower(M, R, lam):
    return M ** 2 / (R * lam)


if __name__ == "__main__":
    import pandas as pd
    out = []
    for name, mat, fom, contested in ROWS:
        rn_phys = 1.2e-15 * A_MEAN[mat] ** (1 / 3)
        out.append(dict(experiment=name, material=mat, FOM_m2_s3=fom, contested=contested,
                        upper_rN_1fm=upper(fom, 1e-15), rN_phys_fm=rn_phys * 1e15, upper_rN_phys=upper(fom, rn_phys)))
    df = pd.DataFrame(out)
    df.to_csv("janse_window_check.csv", index=False)
    pd.set_option("display.width", 200)
    print(df.to_string(index=False, float_format=lambda x: f"{x:.2e}"))
    d = df[~df.contested & (df.experiment != "Cavendish 1798")]
    i = d.upper_rN_1fm.idxmin()
    print(f"\nUnits: FOM r_N^3 / G^2 is in kg^2 s m^-1; Planck value hbar/G = m_P^2/c = {PLANCK:.2e} kg^2 s m^-1")
    print(f"Best direct measurement: {df.experiment[i]}: l_P^2 D2 <= {df.upper_rN_1fm[i]:.1e} (r_N = 1 fm), "
          f"{df.upper_rN_phys[i]:.1e} (r_N = 1.2 fm A^1/3 = {df.rN_phys_fm[i]:.1f} fm). Janse et al. quote 1e-24.")
    print(f"   Planck value / bound: {PLANCK / df.upper_rN_1fm[i]:.1f} (1 fm: excluded), "
          f"{PLANCK / df.upper_rN_phys[i]:.2f} (physical r_N: allowed), {PLANCK / 1e-24:.2f} (quoted 1e-24: excluded)")
    a = df[df.experiment == "Asenbaum '17"].iloc[0]
    print(f"Contested atom-interferometer point (Asenbaum '17): {a.upper_rN_1fm:.1e} (1 fm) to {a.upper_rN_phys:.1e} "
          f"(physical r_N); Planck value excluded by {PLANCK / a.upper_rN_phys:.0e} to {PLANCK / a.upper_rN_1fm:.0e}")
    c = df[df.experiment == "Cavendish 1798"].iloc[0]
    print(f"Cavendish row (Oppenheim et al.'s original bound): {c.upper_rN_1fm:.1e} (1 fm); Oppenheim et al. quote 1e-9")
    print("\nLower bound M^2/(R lambda):")
    for lab, M_u, R, lam in [("Oppenheim et al. F18 inputs (M = 1e-24 kg, R = 1 nm, 10/s)", 1e-24 / M_U, 1e-9, 10.0),
                             ("Fein et al. 2019 as cited by Janse (25 kDa, R = 1 nm, 133 Hz)", 25000, 1e-9, 133.0),
                             ("Fein et al. 2019, R = 2 nm (molecule size)", 25000, 2e-9, 133.0)]:
        print(f"   {lab}: {lower(M_u * M_U, R, lam):.1e}")
    print("   Janse et al. Eq. 5 quote 1e-35. Their Fig. 1 draws the non-local lower-bound band up to FOM ~ 5e-12 "
          "(read by eye); FOM -> l_P^2 D2 at r_N = 1 fm gives 1e-36, at 3.3 fm 4e-35.")
