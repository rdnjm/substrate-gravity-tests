# REVIEW NOTE (added 3 Dec 2026; code below unchanged).
# The main table labels every n = 1 row 'kappa = 1'. For model B at alpha = 3 the computed kappa is 0.34-0.59
# (longrange_dispersion.py), which gives 0.17-0.30 l_P for the GRB photon row (README) and 1.1-1.9e-32 m for the
# IceCube neutrino row. The proton-energy conditions differ between rows: Maccione et al. assume a proton-dominated
# spectrum; the Auger rows assume a subdominant proton component up to 1e20 eV.
"""Largest allowed substrate grain size from published Lorentz-invariance-violation (LIV) bounds.

Convention: E^2 = p^2 c^2 [1 + s (E/L_n)^n], s = +1 faster (superluminal), -1 slower (subluminal).
Papers differ by O(1) factors in this convention, so every grain size below is order-of-magnitude.

Substrate models (both slower, per the prism test and lattice dispersion):
  A  nearest-neighbour lattice, E = (2 hbar c / a) sin(p a / 2 hbar)  ->  E^2 ~ p^2c^2 [1 - (pa/hbar)^2/12]
     so n = 2 and L_2 = sqrt(12) hbar c / a          ->  a_max = sqrt(12) hbar c / L_2
  B  long-range wiring, coupling ~ r^-alpha: group-speed change dv/c = -kappa (k a)^(alpha-2), so n = alpha - 2
     (n = 1 only at alpha = 3). For n = 1, a_max = hbar c / (kappa L_1), with kappa = lam pi / v0 = 0.34-0.59 for
     lam = 0.25-0.5 (computed in longrange_dispersion.py). kappa = 1 is shown below.
     [Corrected 4 Dec: the first version had a_max = kappa hbar c / L_1, with kappa inverted.]
"""
HBARC = 1.9733e-16      # GeV m
EPL = 1.22e19           # GeV (Planck energy)
LP = 1.616e-35          # m

bounds = [
    # messenger, direction, n, L_n (GeV), source
    ("photons",   "slower", 1, 10 * EPL,     "LHAASO GRB 221009A time of flight (95% CL)"),
    ("photons",   "slower", 2, 6e-8 * EPL,   "LHAASO GRB 221009A time of flight (95% CL)"),
    ("neutrinos", "slower", 1, 3.0e16,       "IceCube-170922A / TXS 0506+056 (Ellis et al. arXiv:1807.05155, M_1 > 3e16 GeV)"),
    ("photons",   "faster", 1, 1.42e24,      "LHAASO photon decay, 1.4 PeV photon"),
    ("photons",   "faster", 2, 1.0e15,       "photon splitting, LHAASO"),
    ("neutrinos", "faster", 1, 1.1e30,       "KM3-230213A, no neutrino splitting (extragalactic assumed)"),
    ("neutrinos", "faster", 2, 1.1e19,       "KM3-230213A, no neutrino splitting (extragalactic assumed)"),
    ("neutrinos", "?",      2, 5.0e19,       "KM3-230213A spectrum fit (Yang et al.; sign not confirmed here)"),
]

print(f"{'messenger':10s} {'dir':7s} n  {'bound L_n (GeV)':>16s}  {'L_n/E_Pl':>9s}  {'max grain a':>12s}  {'in Planck lengths':>17s}  applies to")
for m, d, n, L, src in bounds:
    a = (12 ** 0.5) * HBARC / L if n == 2 else HBARC / L
    model = "A lattice" if n == 2 else "B long-range (kappa=1)"
    print(f"{m:10s} {d:7s} {n}  {L:16.2e}  {L/EPL:9.1e}  {a:12.2e}  {a/LP:17.2e}  {model}   [{src}]")

# ---- added: cosmic-ray (proton) bounds on the quadratic case, both signs ----
# Maccione, Taylor, Mattingly & Liberati 2009 (Auger spectrum, EFT): dispersion E^2 = p^2 + eta p^4 / M_Pl^2.
# Lattice model A gives eta = -(1/12) (a M_Pl / hbar c)^2  ->  a_max = sqrt(12 |eta|) * l_P.
print("\nQuadratic case from ultra-high-energy cosmic rays (protons), lattice model A:")
for label, eta in [("generic two-sided bound |eta_p| < 1e-6", 1e-6),
                   ("proton and pion both negative, nearly equal (what a universal slowing substrate gives) |eta_p| < 1e-3", 1e-3)]:
    a = (12 * eta) ** 0.5 * LP
    print(f"  {label}:  L_2 ~ {EPL/eta**0.5:.1e} GeV ({1/eta**0.5:.0f} E_Pl),  a_max ~ {a:.1e} m = {a/LP:.2f} l_P")

# ---- added 4 Dec: Auger photon-sector bounds (JCAP 01 (2022) 023, arXiv:2112.06773) ----
# Convention E^2 = m^2 + p^2 + delta_n E^(2+n). Subluminal photon bounds exist ONLY if a subdominant proton component
# reaches 1e20 eV; with no protons above 1e19 eV the paper obtains no electromagnetic constraint.
print("\nAuger subluminal-photon bounds, conditional on a proton component up to 1e20 eV:")
d1 = 1e-40 * 1e9          # GeV^-1  (delta_gamma,1 > -1e-40 eV^-1)
d2 = 1e-58 * 1e18         # GeV^-2  (delta_gamma,2 > -1e-58 eV^-2)
for kap in (0.3375, 0.5922):   # model B at alpha = 3, lam = 0.25 / 0.5 (longrange_dispersion.py)
    a = d1 * HBARC / kap
    print(f"  model B (alpha = 3, kappa = {kap}): a_max ~ {a:.1e} m = {a/LP:.1e} l_P")
a = (12 * d2) ** 0.5 * HBARC
print(f"  model A (lattice, n = 2): a_max ~ {a:.1e} m = {a/LP:.2f} l_P")
