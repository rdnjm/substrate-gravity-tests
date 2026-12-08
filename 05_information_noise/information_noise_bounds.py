"""
Information-dependent 'rendering noise': bounds from published matter-wave experiments (corrected version).

Hypothesis family: a substrate that renders gravity adds decoherence of a superposition at rate Gamma = Lambda_I * I,
I an information measure of the object:
    D1  I = internal (vibrational) entropy S, in k_B
    D2  I = number of constituent atoms N
    D3  I = configurational information, in bits (conformers at fixed composition and energy)

Bound: coherence kept for time tau with unexplained visibility loss below delta  =>  Gamma_eff * tau <= -ln(1 - delta).
With a CSL-type Gaussian localisation kernel of length r_c, Gamma_eff = Lambda I (1 - exp(-dx^2 / 4 r_c^2)), dx = grating
period; for r_c >> dx the bound weakens as (2 r_c/dx)^2.  The per-experiment numbers printed below are for r_c << dx.

Changes from the original (see information_noise_review.md):
  - Fein 2019: delta = 0.10 (paper: fringes reach >90 % of the expected visibility), was 0.30 (assumed)
  - Pedalino 2026: N = 7390 (170 kDa / 23 u), was 7000
  - grating period dx per experiment, used for the r_c dependence
  - the time-dilation comparison is replaced by thermal-emission decoherence (thermal_emission.py); time-dilation
    decoherence (Pikovski et al., Nat. Phys. 11, 668 (2015)) is negligible here (printed for the record)
  - bulk-heating consistency check for D2 (nonint_checks.py), and the noise model is stated: white, non-dissipative
Requires numpy, matplotlib.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

K_CM = 0.6950348   # Boltzmann constant in cm^-1 per K
NOISE_MODEL = "white, non-dissipative localisation noise (CSL-type Gaussian kernel)"


def s_modes(freqs_cm, T):
    """vibrational entropy (k_B) and energy variance (in (k_B T)^2 units) of harmonic modes."""
    x = freqs_cm / (K_CM * T)
    n = 1 / np.expm1(x)
    S = np.sum((n + 1) * np.log(n + 1) - n * np.log(n))
    varE = np.sum((x ** 2) * n * (n + 1))
    return S, varE


def c70_freqs():
    # 204 modes; C70 fundamentals span roughly 220-1570 cm^-1 (ASSUMED uniform spread)
    return np.linspace(220, 1570, 204)


def organic_freqs(n_modes):
    # large fluorinated porphyrin: ASSUMED spectrum, 30% 20-400 cm^-1, 60% 400-1600, 10% 2900-3100
    a, b = int(0.3 * n_modes), int(0.6 * n_modes)
    return np.concatenate([np.linspace(20, 400, a), np.linspace(400, 1600, b),
                           np.linspace(2900, 3100, n_modes - a - b)])


def debye_freqs(n_atoms, theta_D=158.0):
    # sodium cluster, Debye model, theta_D(Na) = 158 K
    n = 3 * n_atoms
    u = np.linspace(0, 1, n + 1)[1:]
    return K_CM * theta_D * u ** (1 / 3)


EXP = [
    # Corrected 3 Dec 2026 (review M4): the 1,948-atom oligoporphyrin of Fein et al. 2019 is C707H260F908N16S53Zn4,
    # formula mass 28,189 u from standard atomic weights (was entered as 25,000 u). Only the linear-in-mass toy row uses it.
    dict(key="c70", name="C70, no heating\n(Hackermüller 2004)", mass=840, N=70, T=900, tau=4.0e-3, delta=0.2, dx=991e-9,
         freqs=c70_freqs(), conf_bits=0.0,
         note="tau 4 ms, 900 K source, d = 991 nm (paper); delta ASSUMED 0.2"),
    dict(key="porph", name="Oligoporphyrin ~28 kDa\n(Fein 2019, LUMI)", mass=28189, N=1948, T=500, tau=7.0e-3, delta=0.10,
         dx=266e-9, freqs=organic_freqs(3 * 1948 - 6), conf_bits=590.0,
         note="tau >7 ms, up to 2000 atoms, >90% of expected visibility (paper); T ASSUMED 500 K; d = 266 nm ASSUMED (LUMI); "
              "conf bits ASSUMED ~370 rotatable bonds x log2(3)"),
    dict(key="na", name="Na cluster ~170 kDa\n(Pedalino 2026)", mass=170000, N=7390, T=80, tau=12.3e-3, delta=0.22, dx=133e-9,
         freqs=debye_freqs(7390), conf_bits=0.0,
         note="L = 0.983 m, v ~ 160 m/s, d = 133 nm, global factor 0.78, 77-80 K aggregation gas (paper); "
              "internal T = gas T ASSUMED (lower entropy -> weaker, i.e. conservative, D1 bound)"),
]


def ceilings():
    """per-experiment ceilings (r_c << dx) on Lambda for D1, D2, D3 and a linear-in-mass toy (per u)."""
    out = []
    for e in EXP:
        S, _ = s_modes(e["freqs"], e["T"])
        Lg = -np.log(1 - e["delta"])
        out.append(dict(e, S=S, D1=Lg / (e["tau"] * S), D2=Lg / (e["tau"] * e["N"]),
                        D3=Lg / (e["tau"] * e["conf_bits"]) if e["conf_bits"] > 0 else np.nan,
                        lin_mass=Lg / (e["tau"] * e["mass"])))
    return out


def lambda_int(variant, r_c):
    """allowed Lambda(r_c) from interferometry: minimum over experiments of ceiling / (1 - exp(-dx^2/4 r_c^2))."""
    vals = []
    for c in ceilings():
        if np.isfinite(c[variant]):
            vals.append(c[variant] / -np.expm1(-c["dx"] ** 2 / (4 * np.asarray(r_c) ** 2)))
    return np.min(vals, axis=0)


if __name__ == "__main__":
    from thermal_emission import ln_visibility
    print(f"Noise model: {NOISE_MODEL}\n")
    print("Per-experiment information measures and ceilings (order of magnitude, r_c << grating period)\n")
    rows = ceilings()
    for r in rows:
        print(r["name"].replace("\n", " "))
        print(f"   S = {r['S']:8.0f} k_B   N = {r['N']}   tau = {r['tau']*1e3:.1f} ms   delta = {r['delta']}   d = {r['dx']*1e9:.0f} nm")
        print(f"   D1 Lambda_S < {r['D1']:.2e} /s per k_B    D2 Lambda_N < {r['D2']:.2e} /s per atom"
              f"    linear-in-mass toy (not CSL) < {r['lin_mass']:.2e} /s per u")
        if np.isfinite(r["D3"]):
            print(f"   D3 Lambda_c < {r['D3']:.2e} /s per bit")
        print(f"   [{r['note']}]\n")

    # time dilation, for the record: tau_dec = sqrt(2) hbar c^2 / (dE g dx), vertical separation only
    hbar, c, g, kB = 1.054571817e-34, 2.99792458e8, 9.81, 1.380649e-23
    S9, v9 = s_modes(c70_freqs(), 900)
    tau_td = np.sqrt(2) * hbar * c ** 2 / (np.sqrt(v9) * kB * 900 * g * 1e-6)
    print(f"Time-dilation decoherence, C70 at 900 K, 1 um VERTICAL separation: tau_dec = {tau_td:.1e} s "
          f"(visibility loss in 4 ms ~ {(4e-3/tau_td)**2:.0e}); zero for the horizontal separations used here.\n")

    print("Temperature dependence, C70 heated (what a heating series must separate):")
    Ts = np.array([900, 1200, 1500, 1700, 1900])
    for T in Ts:
        S, _ = s_modes(c70_freqs(), T)
        print(f"   T = {T:4d} K: entropy x{S/S9:4.2f}   thermal-emission ln(V/V0) = {ln_visibility(T,'c70'):.1e} (C70-like sigma)"
              f"  / {ln_visibility(T,'flat'):.1e} (flat sigma)")

    from nonint_checks import d2_bulk_heating_summary
    print("\nD2 consistency check against bulk heating (white, non-dissipative noise):")
    for line in d2_bulk_heating_summary():
        print("   " + line)

    # plot
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.4))
    names = [r["name"] for r in rows]; x = np.arange(len(rows)); w = 0.26
    ax[0].bar(x - w, [r["D1"] for r in rows], w, label="D1: per k_B entropy")
    ax[0].bar(x, [r["D2"] for r in rows], w, label="D2: per atom")
    ax[0].bar(x + w, [0 if np.isnan(r["D3"]) else r["D3"] for r in rows], w, label="D3: per config. bit")
    ax[0].set_yscale("log"); ax[0].set_xticks(x); ax[0].set_xticklabels(names, fontsize=8)
    ax[0].set_ylabel("upper bound on Λ (1/s per unit), r_c ≪ d"); ax[0].set_title("Interferometric ceilings")
    ax[0].legend(fontsize=8)
    Tf = np.linspace(900, 2000, 45)
    Sf = np.array([s_modes(c70_freqs(), T)[0] for T in Tf])
    ax[1].plot(Tf, 1 - np.exp(-56 * 4e-3 * (Sf - Sf[0]) / Sf[0]), label="extra noise ∝ entropy (at today's C70 ceiling)")
    for shape, ls in (("c70", "--"), ("flat", ":")):
        ax[1].plot(Tf, [1 - np.exp(ln_visibility(T, shape)) for T in Tf], ls, label=f"thermal emission (σ_abs: {shape})")
    ax[1].set_yscale("log"); ax[1].set_ylim(1e-5, 1)
    ax[1].set_xlabel("C70 internal temperature (K)"); ax[1].set_ylabel("visibility loss relative to 900 K")
    ax[1].set_title("Heating series: thermal emission is the background"); ax[1].legend(fontsize=8)
    plt.tight_layout(); plt.savefig("information_noise_bounds.png", dpi=150)
    print("\nsaved information_noise_bounds.png")
