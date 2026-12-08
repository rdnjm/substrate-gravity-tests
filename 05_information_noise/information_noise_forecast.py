"""
Forecast for proposed tests of information-dependent noise (corrected version; see information_noise_review.md).

T1 (D1, entropy): heating series of C70. The background is thermal-emission decoherence (Hackermueller et al. 2004;
    thermal_emission.py), not time dilation. Fit ln V(T) = a - b * S(T)/S(900 K) - A * E(T) [- c (T - 900 K)] with the
    emission amplitude A free; report how often b > 0 is detected at 3 sigma and the false-alarm rate when the true
    emission spectrum differs from the fitted template.
T2 (D2, atoms at fixed mass): gold cluster (127 atoms) vs the functionalised oligoporphyrin at 25 kDa, using the
    atom density of C707H260F908N16S53Zn4 (1,948 atoms at 28.19 kDa, i.e. ~1,728 atoms per 25 kDa), the high-N species
    actually demonstrated (Fein et al. 2019); species-dependent systematics 5-20 %; a pressure scan
    separates collisional decoherence (proportional to pressure) from a pressure-independent species difference.
Interpretation note (nonint_checks.py): white, non-dissipative D1/D2/D3 noise acting on constituents (reading R1) is
    already excluded by heating data; these tests are meaningful only for the whole-body reading (R2) or for coloured /
    dissipative variants.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from information_noise_bounds import s_modes, c70_freqs, ceilings
from thermal_emission import ln_visibility

KB = 1.380649e-23
M = 25000.0
N_AU = M / 197.0
M_POR = 28189.0                                 # C707H260F908N16S53Zn4 (Fein et al. 2019), 1,948 atoms, standard atomic weights
N_POR = 1948 * M / M_POR                        # oligoporphyrin atoms at 25 kDa, N/m = 0.0691 per u
# Corrected 3 Dec 2026 (review M4): was 1948 * M / 25000 (N/m = 0.078 per u), which overstated the atom density 13 %.
CEIL = {c["key"]: c for c in ceilings()}
CEIL_N = CEIL["na"]["D2"]
CEIL_S_C70 = CEIL["c70"]["D1"]


# ---------------- T2 ----------------
def t2_reach(tau, sig_stat, sig_sys, n_lo=N_AU, n_hi=N_POR, pressures=None):
    """3-sigma reach on Lambda_N from the ln visibility ratio; with a pressure scan the species difference is the
    intercept of a straight-line fit in pressure (statistical error inflated accordingly)."""
    if pressures is None:
        stat = np.sqrt(2) * sig_stat
    else:
        p = np.asarray(pressures, float)
        stat = np.sqrt(2) * sig_stat * np.sqrt(np.sum(p ** 2) / (len(p) * np.sum(p ** 2) - np.sum(p) ** 2))
    err = np.sqrt(stat ** 2 + 2 * sig_sys ** 2)
    return 3 * err / ((n_hi - n_lo) * tau)


def collisional_loss(radius_nm, p_mbar, tau, T=300.0, v_gas=1770.0, r_gas_nm=0.15):
    """rough geometric collisional decoherence (each collision with residual H2 resolves the path): 1 - exp(-n sigma v tau)."""
    n = p_mbar * 100 / (KB * T)
    sigma = np.pi * ((radius_nm + r_gas_nm) * 1e-9) ** 2
    return 1 - np.exp(-n * sigma * v_gas * tau)


def radius_nm(mass_u, density_g_cm3):
    vol = mass_u * 1.66053907e-24 / density_g_cm3
    return (3 * vol / (4 * np.pi)) ** (1 / 3) * 1e7


# ---------------- T1 ----------------
def t1_mc(g0, sig, Ts, true_shape="c70", fit_shape="c70", linear=False, trials=4000, seed=2):
    """fraction of simulated heating series in which the entropy amplitude b is detected at > 3 sigma."""
    fr = c70_freqs(); tau = 4e-3
    S = np.array([s_modes(fr, T)[0] for T in Ts]); S = S / S[0]
    E_true = -np.array([ln_visibility(T, true_shape) for T in Ts])
    E_fit = -np.array([ln_visibility(T, fit_shape) for T in Ts])
    cols = [np.ones_like(S), S, E_fit] + ([np.asarray(Ts, float) - Ts[0]] if linear else [])
    A = np.vstack(cols).T
    cov = np.linalg.inv(A.T @ A) * sig ** 2
    sb = np.sqrt(cov[1, 1])
    rng = np.random.default_rng(seed)
    y0 = -g0 * tau * S - E_true
    coef = np.linalg.lstsq(A, (y0[:, None] + rng.normal(0, sig, (len(Ts), trials))), rcond=None)[0]
    return float(np.mean(-coef[1] / sb > 3)), float(sb / tau)


if __name__ == "__main__":
    print(f"T2: gold cluster (N={N_AU:.0f}) vs oligoporphyrin (N={N_POR:.0f}) at {M:.0f} u;  today's Lambda_N ceiling "
          f"{CEIL_N:.2e} /s\n")
    for tau in (7e-3, 12e-3, 25e-3):
        sig_n = CEIL_N * (N_POR - N_AU) * tau
        print(f" tau={tau*1e3:4.0f} ms: at today's ceiling the species difference is {100*(1-np.exp(-sig_n)):.1f}% in visibility")
    print("\n reach (3 sigma) on Lambda_N in units of today's ceiling, stat error 2% per species:")
    for tau in (7e-3, 12e-3, 25e-3):
        print("   tau=%4.0f ms  " % (tau * 1e3) + "  ".join(
            f"sys {s:.2f}: {t2_reach(tau, 0.02, s)/CEIL_N:5.2f}x" for s in (0.05, 0.10, 0.20)))
    ps = [1, 2, 4, 8]
    print(f"   with a 4-point pressure scan ({ps} x 9e-9 mbar), tau=12 ms, sys 0.10: "
          f"{t2_reach(12e-3, 0.02, 0.10, pressures=ps)/CEIL_N:.2f}x")
    r_au, r_por = radius_nm(M, 19.3), radius_nm(M, 1.5)
    for p in (9e-9, 7.2e-8):
        la, lp = collisional_loss(r_au, p, 12e-3), collisional_loss(r_por, p, 12e-3)
        print(f"   collisional loss (rough, geometric, H2 at 300 K), p = {p:.1e} mbar: gold (r={r_au:.2f} nm) {100*la:.2f}%, "
              f"porphyrin (r={r_por:.2f} nm, density 1.5 ASSUMED) {100*lp:.2f}%  -> differential {100*(lp-la):.2f}%")

    print("\nT1: heating series, C70, thermal emission as background (amplitude free in the fit)")
    for label, Ts in (("900-1900 K", np.linspace(900, 1900, 6)), ("900-1600 K", np.linspace(900, 1600, 6))):
        print(f"  window {label}:")
        for g0 in (20.0, 56.0, 100.0):
            for sig in (0.005, 0.01):
                p_ok, _ = t1_mc(g0, sig, Ts)
                p_lin, _ = t1_mc(g0, sig, Ts, linear=True)
                print(f"    extra rate {g0:4.0f}/s at 900 K (C70 ceiling = {CEIL_S_C70*s_modes(c70_freqs(),900)[0]:.0f}/s), "
                      f"error {sig:.3f}: detected {100*p_ok:3.0f}%   (+ linear drift term: {100*p_lin:3.0f}%)")
        fa, _ = t1_mc(0.0, 0.01, Ts, true_shape="flat", fit_shape="c70")
        print(f"    false alarm, no entropy noise, true emission spectrum 'flat' but fitted with 'c70' template: {100*fa:.0f}%")

    # plot
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.3))
    sys_grid = np.logspace(-2.3, -0.6, 50)
    for tau, c in ((7e-3, "#2a6fdb"), (12e-3, "#d9822b"), (25e-3, "#3a9d5d")):
        ax[0].plot(sys_grid, [t2_reach(tau, 0.02, s) for s in sys_grid], color=c, label=f"τ = {tau*1e3:.0f} ms")
    ax[0].axhline(CEIL_N, color="grey", ls=":", label="today's ceiling (Na clusters)")
    ax[0].axvline(0.22, color="grey", ls="--", lw=0.8, label="Pedalino 2026 unexplained factor")
    ax[0].set_xscale("log"); ax[0].set_yscale("log"); ax[0].set_xlabel("species-dependent systematic error on visibility")
    ax[0].set_ylabel("3σ reach on Λ_N (1/s per atom)"); ax[0].set_title("Gold vs oligoporphyrin at 25 kDa")
    ax[0].legend(fontsize=8)
    Tf = np.linspace(900, 1900, 50); fr = c70_freqs()
    Sf = np.array([s_modes(fr, T)[0] for T in Tf])
    ax[1].plot(Tf, np.exp(-56 * 4e-3 * (Sf - Sf[0]) / Sf[0]), label="entropy-like noise at today's C70 ceiling")
    for shape, ls in (("c70", "--"), ("flat", ":")):
        ax[1].plot(Tf, [np.exp(ln_visibility(T, shape)) for T in Tf], ls, label=f"thermal emission (σ_abs: {shape})")
    ax[1].set_xlabel("internal temperature (K)"); ax[1].set_ylabel("normalised visibility")
    ax[1].set_title("Heating series: emission switches on inside the window"); ax[1].legend(fontsize=8)
    plt.tight_layout(); plt.savefig("information_noise_forecast.png", dpi=150)
    print("\nsaved information_noise_forecast.png")
