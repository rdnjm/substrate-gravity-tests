"""
Do the information-noise variants survive outside interferometers?  Implements prereg_information_noise_nonint.md.

X(r_c) = Lambda_int(r_c) / Lambda_benchmark(r_c): how far the interferometric ceiling sits above what a
non-interferometric benchmark allows.  Verdict on X_min over r_c in [1e-9, 1e-3] m:
  excluded X_min >= 10, marginal 1 <= X_min < 10, survives X_min < 1.
Noise model: white, non-dissipative, CSL-type Gaussian localisation kernel.
  R1 (local): each constituent j is localised at rate Lambda I_j -> heating P = sum_j 3 Lambda I_j hbar^2 / (4 m_j r_c^2)
  R2 (whole body): CM localised at rate Lambda I_body -> D_p = Gamma hbar^2/(2 r_c^2), one-sided S_F = 2 D_p
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from information_noise_bounds import lambda_int

HBAR, U, KB = 1.054571817e-34, 1.66053907e-27, 1.380649e-23
RC = np.logspace(-9, -3, 601)

# ---- benchmarks (values fixed in the pre-registration) ----
EARTH_W_PER_KG = 47e12 / 5.97e24              # B1: 47 TW (Davies & Davies 2010) / Earth mass
CRYO_W_PER_KG = 10e-12                        # B2: ~10 pW/kg unaccounted (Adler & Vinante 2018)
ICE_W_PER_KG = 0.06 / (917 * 2000)            # B3: geothermal 0.06 W/m^2 over a 2 km column of ice
PAULING_BITS = np.log(1.5) / np.log(2)        # B3: k_B ln(3/2) per H2O, in bits
LPF_ASD, LPF_M = 1.74e-15, 1.928              # B4: m s^-2 / sqrt(Hz), kg (Armano et al. 2018)
LPF_S_PER_ATOM, LPF_ATOM_U = 5.5, 196.0       # B4: entropy per atom (k_B) at 293 K, mean atomic mass of Au-Pt


def heating_per_kg(lam, info_per_atom, m_atom_u, r_c):
    m = m_atom_u * U
    return lam * info_per_atom * 3 * HBAR ** 2 / (4 * m * r_c ** 2) / m


def x_r1(variant, info_per_atom, m_atom_u, budget):
    lam = lambda_int(variant, RC)
    return heating_per_kg(lam, info_per_atom, m_atom_u, RC) / budget


def x_r2_lpf(variant="D1"):
    """whole-body reading: test-mass CM localised at rate Lambda * I_body; I per atom = 5.5 k_B (D1) or 1 atom (D2)."""
    lam = lambda_int(variant, RC)
    n_atoms = LPF_M / (LPF_ATOM_U * U)
    info_per_atom = {"D1": LPF_S_PER_ATOM, "D2": 1.0}[variant]
    gamma = lam * info_per_atom * n_atoms
    s_f = 2 * gamma * HBAR ** 2 / (2 * RC ** 2)                 # one-sided force PSD, N^2/Hz
    asd_dg = np.sqrt(2 * s_f) / LPF_M                            # differential acceleration ASD of two independent TMs
    return (asd_dg / LPF_ASD) ** 2                              # ratio of PSDs = ratio of Lambdas


def verdict(xmin):
    return "excluded" if xmin >= 10 else ("marginal" if xmin >= 1 else "survives")


def table():
    rows = []
    def add(var, reading, bench, X, prereg=True):
        i = int(np.argmin(X))
        rows.append(dict(variant=var, reading=reading, benchmark=bench, X_min=float(X[i]), r_c_at_min=float(RC[i]),
                         X_at_100nm=float(np.interp(-7, np.log10(RC), X)), verdict=verdict(float(X[i])),
                         pre_registered=prereg))
    add("D1 entropy", "R1 local", "B1 Earth heat flow", x_r1("D1", 3.0, 56.0, EARTH_W_PER_KG))
    add("D1 entropy", "R2 whole body", "B4 LISA Pathfinder", x_r2_lpf("D1"))
    add("D2 atoms", "R1 local", "B1 Earth heat flow", x_r1("D2", 1.0, 56.0, EARTH_W_PER_KG))
    add("D2 atoms", "R1 local", "B2 cryogenic bulk (m_a = 200 u)", x_r1("D2", 1.0, 200.0, CRYO_W_PER_KG))
    add("D3 config. bits", "R1 local", "B3 Antarctic ice", x_r1("D3", PAULING_BITS, 18.0, ICE_W_PER_KG))
    add("D2 atoms", "R2 whole body", "B4 LISA Pathfinder (post hoc)", x_r2_lpf("D2"), prereg=False)
    return rows


def d2_bulk_heating_summary():
    return [f"{r['benchmark']}: X_min = {r['X_min']:.2g} -> {r['verdict']}" for r in table()
            if r["variant"].startswith("D2") and r["reading"].startswith("R1")]


if __name__ == "__main__":
    import csv
    rows = table()
    for r in rows:
        print(f"{r['variant']:16s} {r['reading']:14s} {r['benchmark']:34s} X_min = {r['X_min']:9.3g} "
              f"(at r_c = {r['r_c_at_min']:.1e} m; X at 100 nm = {r['X_at_100nm']:.3g})  -> {r['verdict']}"
              + ("" if r["pre_registered"] else "   [post hoc, not pre-registered]"))
    print("\nNot assessed: D1/D2/D3 under coloured or dissipative noise; D3 under R2 (no configurationally disordered "
          "free test mass benchmark).")
    with open("nonint_checks.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    print("saved nonint_checks.csv")
