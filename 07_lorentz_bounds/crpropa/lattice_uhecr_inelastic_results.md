# Lattice grain-size bounds from UHECR: main emission model with inelastic emission

*Jeremy Jacala — results note for review item 5 and the round-2 follow-ups (computed 11–12 Dec 2026; code in
`07_lorentz_bounds/crpropa`). This note supersedes the main result of `lattice_uhecr_cascade_results.md`, which used a
dipole elastic kernel (−0.295) and is kept as the record of that stage.*

Bounds are on log₁₀(a/l_P) for the nearest-neighbour parton-composite lattice, E = p + m²/2p − (ξ/2) S_X p³,
ξ = (a/l_P)²/(12 M_P²), M_P = 1.22089×10¹⁹ GeV, S_X from Gagnon & Moore (2004). A grain size is excluded when
ΔD = D(a) − D(no lattice) ≥ 3.84; the bound is the interpolated crossing on the 0.1-dex grid.

## 1. Summary

| quantity | dipole cascade (previous note) | **main model (this note)** |
|---|---|---|
| Mixed fit, EPOS-LHC | −0.295 | **−0.373** (grid: −0.3 excluded, Δ = 6.63; −0.4 allowed, Δ = 2.79) |
| Calibrated with pseudo-data (800 per hypothesis + 2 × 300 alternative truths) | −0.28 (200 per hypothesis) | **−0.38** at the tested grain sizes; −0.40 … −0.34 over all hypotheses and truths |
| Variants with acceptable no-lattice fits | −0.64 … +0.17 | **−0.65 … −0.03** |
| X_max scale profiled as a nuisance (s = −2 … +1) | −0.27 (provisional) | **−0.28** (ŝ = −1) |
| Pure protons, spectrum-viable sources (best; range) | −2.1 (−3.5 … −1.9) | **−2.1 (−3.6 … −1.9)** |
| Threshold floor (any composition ≤ Fe / protons) | +1.5 / −2.0 | unchanged |

Main model = cascade with elastic emission using the Sachs form factors (BBBA05), inelastic emission N → Xγ from
measured structure functions (Christy–Bosted below W = 3 GeV, ALLM97 above), and pion emission N → Nπ.

1. Replacing the dipole elastic kernel by the Sachs form factors moves the bound from −0.295 to −0.357; adding the
   inelastic channel moves it to −0.373.
2. Inelastic emission opens at P = E/E_th = 1.10 and exceeds elastic emission above P ≈ 1.9 (proton). The fits that
   shape the bound inject nucleons near threshold, so its effect on the bound is small.
3. Varying the inelastic modelling (rate ×2 or ×0.5; leading nucleon at its maximum fraction or flat at all W) changes
   the crossing by at most 0.001.

## 2. Inelastic emission rate

Rate (tree level, collinear; lattice enters through the dispersion relations):

dΓ/dy dW² = α/(2p) [2F₁(W², Q²) + k⊥² F₂(W², Q²)/(y² Mν)],  2Mν = W² − m² + Q²,

k⊥² = y(1−y)[ξp⁴D(y) + m²] − yW²,  D(y) = S_γ y³ + S_N[(1−y)³ − 1],  Q² = ξ S_γ (yp)⁴.

For elastic F₁,₂ this reduces to α/(2py²)[2k⊥²𝒟 + y²Q²𝒞] with 𝒟 = (4m²G_E² + Q²G_M²)/(4m² + Q²), 𝒞 = G_M²
(Budnev et al. 1975; same combinations as Luszczak, Schäfer & Szczurek, PRD 93, 074018 (2016)). The existing Sachs
code uses the on-shell Q² in the 𝒞 term; the two forms agree to 1–7 %.

Structure functions: Christy & Bosted, PRC 81, 055213 (2010) (proton) and Bosted & Christy, PRC 77, 065206 (2008)
(neutron), tabulated with the authors' F1F209.f (JLab simc_gfortran; compiled with gfortran 16 after replacing one
`ALOG` of a REAL*8 argument by `LOG`). The tabulation reproduces the reference values printed in F1F209.f to 5×10⁻⁴.
Above Q² = 10 GeV² the Q² = 10 value is scaled with the ALLM97 Q² dependence. Above W = 3 GeV: ALLM97 (Abramowicz &
Levy, hep-ph/9712415, Table 2), R = 0.18, F₂ⁿ = F₂ᵖ max(0.25, 1 − 0.8x); linear blend 2.5–3 GeV. ALLM97 check:
σ_γp = 0.114 / 0.169 mb at W = 10 / 200 GeV; F₂(x = 0.1, Q² = 10 GeV²) = 0.39.

Hadronic final state: two-body N π decay (isotropic) for W < 2 GeV, flat leading-nucleon fraction for W ≥ 2 GeV;
one effective pion; π⁰ share 2/3 for W < 1.4 GeV, 1/3 above; charged-pion energy counted as lost.

Γ_inel/Γ_el (`results_vc3/inel_rate_ratio.csv`):

| P | 1.2 | 1.5 | 2 | 3 | 4.3 |
|---|---|---|---|---|---|
| proton | 0.029 | 0.38 | 1.3 | 7.5 | 92 |
| neutron | 0.059 | 0.77 | 2.8 | 13 | 129 |

The main-model total rate is at least 3.7 (proton) and 1.7 (neutron) times the dipole rate for every P ≤ 4.3.

Mean final nucleon energy E_f/E_th (proton injected at P):

| P | fixed y* | dipole | point-like | Sachs | Sachs + inelastic |
|---|---|---|---|---|---|
| 1.2 | 0.392 | 0.643 | 0.321 | 0.632 | 0.625 |
| 1.5 | 0.490 | 0.664 | 0.378 | 0.691 | 0.655 |
| 2 | 0.653 | 0.681 | 0.405 | 0.703 | 0.626 |
| 3 | 0.979 | 0.706 | 0.418 | 0.698 | 0.571 |
| 4.3 | 0.458 | 0.701 | 0.421 | 0.690 | 0.577 |
| 10 | 0.348 | 0.629 | 0.421 | 0.655 | 0.571 |

Cooling tables (`vc_cool3.py`): 0.001-dex grid up to P = 31.6, 500 stratified samples per grid point and channel,
proton and neutron tables mixed by Z/A; energy closure ≤ 2×10⁻⁷.

## 3. Mixed-composition fit (CPU fitter `10_mixed_fit.py`, 22 grain-size settings)

| configuration | D_LI | bound |
|---|---|---|
| EPOS-LHC, main model | 43.37 | −0.373 |
| EPOS-LHC, Sachs elastic only | 43.37 | −0.357 |
| EPOS-LHC, dipole elastic (previous main) | 43.37 | −0.295 |
| inelastic rate ×2 / ×0.5 | 43.37 | −0.373 / −0.373 |
| leading nucleon at maximum / flat at all W | 43.37 | −0.373 / −0.372 |
| Sibyll 2.1 | 84.26 | −0.879 |
| QGSJetII-04 | 145.77 | −0.881 |
| fit from 10^19.0 eV | 30.78 | −0.034 |
| ⟨X_max⟩ only | 23.01 | −0.646 |
| X_max +1σ_sys | 69.65 | −0.835 |
| X_max −1σ_sys | 33.94 | −0.289 |
| X_max +0.5 / −0.5 / −1.5 / −2 σ_sys | 54.98 / 36.98 / 34.46 / 38.52 | −0.504 / −0.308 / −0.239 / −0.209 |

- No lattice term lowers D by more than 0.04 in any configuration.
- At −0.3 (main model) the best fit injects He and N (0.67, 0.31 at 1 EeV) and no protons; relative to no lattice,
  D_J +7.0, D_X +3.1, D_S −3.5 (σ(X_max) prefers the lattice fit; the exclusion comes from the spectrum and ⟨X_max⟩).
- Fit from 10^19.0 eV: profile below Δ = 1.2 up to −0.1, no minimum below the no-lattice value; at 0.0 the exclusion
  comes from the spectrum (+2.5) and ⟨X_max⟩ (+4.0).
- X_max-scale nuisance (penalty s², s ∈ {−2, −1.5, −1, −0.5, 0, 0.5, 1}): ŝ = −1 without a lattice (D 43.37 → 34.94),
  ŝ = −1.5 from −0.2 to +0.1; crossing −0.281 (`results_vc3/xmax_nuisance_profile_main.csv`).
- Above the bound, best fits on the γ = −1.5 grid edge have Δ ≥ 8.6.
- The GPU fitter reproduces the CPU real-data profile of the main model to better than 10⁻⁴.

## 4. Pseudo-data calibration (main model, `14_gpu_fit.py`, 6,623 combinations with real-data ΔD < 50)

No lattice in the data (800): crossing median −0.44, 68 % −0.56 … −0.30, 95 % −0.68 … +0.29; observed −0.373 at the
71st percentile.

| truth | n | P(t ≥ 3.84) | t95 | P(q ≥ 3.84) | crossing at t95 |
|---|---|---|---|---|---|
| −0.5, best fit | 800 | 2.4 ± 0.5 % | 2.82 | 2.4 % | −0.399 |
| −0.4, best fit | 800 | 4.2 ± 0.7 % | 3.64 | 3.9 % | −0.378 |
| −0.3, best fit | 800 | 4.0 ± 0.7 % | 3.69 | 3.8 % | −0.377 |
| −0.2, best fit | 800 | 7.2 ± 0.9 % | 4.81 | 7.1 % | −0.347 |
| −0.3, energy scale 1.00, γ = 0.6, log R = 18.70 | 300 | 8.7 ± 1.6 % | 5.05 | 7.3 % | −0.341 |
| −0.3, energy scale 1.00, γ = 0.5, log R = 18.65 | 300 | 2.0 ± 0.8 % | 2.78 | 1.0 % | −0.401 |

The calibration depends on the nuisance parameters of the truth (t95 at −0.3 from 2.8 to 5.1). In every case −0.3 is
excluded (observed Δ = 6.63) and −0.4 allowed. Pseudo-datasets 800–999 were not run (stopped on request; the
remaining 200 would take about 2.8 h of GPU). Files: `results_vc3/calibration/`.

## 5. Pure compositions (`05_analyse.py --cool full3`, CRPropa runs on WSL)

| species | viable models | best | strongest | weakest | floor |
|---|---|---|---|---|---|
| p | 15 | −2.1 | −3.6 | −1.9 | −2.0 |
| He | 14 | −2.0 | −3.4 | −1.9 | −0.8 |
| N | 20 | −3.0 | −3.8 | −1.8 | +0.3 |
| Si | 38 | −3.6 | −3.6 | +0.9 | +0.9 |
| Fe | 1 | +1.4 | +1.4 | +1.4 | +1.5 |

## 6. Limitations

- The excited hadronic state is given the nucleon's lattice coefficient; the hadronic tensor is evaluated at the
  photon's off-shellness, ignoring the nucleon's own (≤ 7 % on the elastic rate).
- Structure functions above W = 3 GeV and above Q² = 10 GeV² are extrapolations; the hadronic final state is modelled
  simply. The brackets in Sec. 3 change the bound by ≤ 0.001.
- The calibration covers EPOS-LHC and the main model only; the complete-model-set check was done in the earlier
  (fixed-y*) version.
- Nuclei are treated by superposition; coherent emission is not modelled.

## 7. Files

| file | content |
|---|---|
| `vc_inel.py` | structure functions (Christy–Bosted table + ALLM97) and inelastic rate density |
| `vc_cool3.py` | three-channel cooling tables (Sachs elastic, pion, inelastic) |
| `data/christy_bosted_F1F2.txt` | F₁, F₂ for p and n on a (Q², W) grid, from F1F209.f via `inel/tab.f` |
| `inel/tab.f` | tabulation driver (F1F209.f itself is not redistributed; source: JeffersonLab/simc_gfortran) |
| `17_export_from_matrices.py` | `--cool full3`, `--inel`, `--inel-z`, `--inel-scale`, `--kernel sachs` |
| `05_analyse.py` | `--cool full3` |
| `14_gpu_fit.py` | `--seed`, `--truth-alt` |
| `fig_mixed_fit_paper.py`, `fig_paper_summary_toys.py` | paper Figs. 3, 1 and 4 |
| `results_vc3/` | variants, X_max profile, pure-composition bounds, calibration, rate ratios, cooling table |
