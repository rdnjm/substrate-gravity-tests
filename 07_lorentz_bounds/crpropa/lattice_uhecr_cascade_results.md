# Lattice grain-size bounds from UHECR: emission-cascade results

> **Status (12 Dec 2026):** the main result of this note (dipole elastic kernel, −0.295) is superseded by the main model with Sachs elastic and inelastic emission, −0.373 (calibrated −0.40 … −0.34); see `lattice_uhecr_inelastic_results.md`. This note is kept as the record of that stage.


*Jeremy Jacala — results note for reviewer item 2.1 and follow-ups (computed 10–11 Dec 2026; code in `07_lorentz_bounds/crpropa`).*

Bounds are on log₁₀(a/l_P) for the nearest-neighbour parton-composite lattice with dispersion
E = p + m²/2p − (ξ/2) S_X p³, ξ = (a/l_P)²/(12 M_P²), M_P = 1.22089×10¹⁹ GeV, and lattice coefficients S_X from
Gagnon & Moore (2004): S_p = 0.546 %, S_n = 0.553 %, S_π = 1.14 %, S_γ = 76.9 %, S_e = 71.6 %.
A grain size is excluded when ΔD = D(a) − D(no lattice) ≥ 3.84; the bound is the linearly interpolated crossing on the
0.1-dex grid (all larger grid points excluded).

## 1. Summary

| quantity | previous (fixed y*) | this note (emission cascade) |
|---|---|---|
| Mixed-composition fit, EPOS-LHC | −0.44 | **-0.295** (calibrated −0.28) |
| Range over emission-kernel shapes | – | −0.50 … −0.31 |
| Range over fit variants with acceptable no-lattice fits | −0.82 … −0.37 | −0.64 … +0.17 |
| Pure protons, spectrum-viable sources (best; range) | −2.2 (−3.7 … −2.0) | −2.1 (−3.5 … −1.9) |
| Threshold floor (any composition ≤ Fe / protons) | +1.5 / −2.0 | unchanged (threshold only) |

Main points:

1. Replacing the instantaneous fixed-fraction emission by a cascade sampled from the computed emission spectra weakens the
   EPOS-LHC mixed-fit bound by 0.15 dex, from −0.44 to -0.295.
2. Most of that difference comes from the photon constraint. Without the Auger photon limits the fixed-y* bound is −0.26; the fixed-fraction
   prescription produced more photons above 10 EeV than the cascade does.
3. The pion channel (computed rate, switched off, or fixed fraction; π⁰ share 0–1) changes the profile by < 10⁻⁵ in D.
   The fits that shape the profile inject almost no nucleons above the pion threshold.
4. Pair emission N → N e⁺e⁻ is negligible: Γ_ee/Γ_γ ≤ 9×10⁻⁵.
5. The shape of the emission kernel is the largest emission-side uncertainty: point-like nucleons give −0.50, a softer form
   factor gives −0.31.
6. Emission completes within metres of the source (completion distance ≤ 38 m at a = l_P), so applying it at the source
   is justified (ℓ_loss/d ≤ 10⁻¹⁹ for the fits that matter).

![Bounds by emission model and fit variant]({{artifact:art_b5ed76ea-ac1b-427c-a567-45795b8c3650}})

*Figure 1. (a) EPOS-LHC profile ΔD versus grain size for the main cascade, the two kernel brackets and the published fixed-fraction
prescription. (b) Bound for each emission model and, under the cascade, for each fit variant; crosses mark the published
fixed-y* value of the same variant, open circles variants without an acceptable no-lattice fit (p < 0.01).*

## 2. Emission rates

All rates are tree level in the collinear limit, with lattice effects entering only through the dispersion relations
(the same approximation for every channel). P = E/E_th(N→Nγ); at fixed P the rates scale as Γ ∝ a^{1/2}.

**Photon emission N → Nγ** (`15_vc_rate.py`), y = photon momentum fraction:

dΓ/dy = α [(1 + (1−y)²) k⊥² + y⁴ m²] / (2E y²(1−y)) · G_D²(|t|),  k⊥² = y(1−y) Q,
Q = ξp⁴[S_γ y³ + S_p((1−y)³ − 1)] − m² y/(1−y),  |t| = ξ S_γ y⁴ p⁴,  G_D = (1 + |t|/0.71 GeV²)⁻².

**Pion emission N → Nπ** (`vc_pion_pair.py`), y = pion momentum fraction. Energy conservation fixes
k⊥² = y(1−y) Q_π with Q_π = ξp⁴[S_π y³ + S_p((1−y)³ − 1)] − m² y/(1−y) − m_π²/y. For the pseudoscalar vertex,
½ Σ|ū′γ₅u|² = (k⊥² + y²m²)/(1−y); with the collinear phase space dΓ/dy = ⟨|M|²⟩/(16πE):

dΓ_π/dy = 3 (g²/4π) (k⊥² + y² m²) / (4E(1−y)) · F²(|t|),  |t| = ξ S_π y⁴ p⁴ − m_π².

The factor 3 counts π⁰ plus the √2-coupled charged pion (π⁰ share 1/3). g²/4π = 13.73 (VPI/GW πN analysis, Pavan et al.,
arXiv:nucl-th/9910040); nominal F is the axial dipole with M_A = 1.026 GeV (Bernard, Elouadrhiri & Meißner,
J. Phys. G 28 (2002) R1).

**Pair emission N → N e⁺e⁻**: factorised leading-order form, a virtual photon of "mass" μ² = s_ee − s_γ followed by
γ* → e⁺e⁻,

dΓ_ee/dy = ∫dz ∫dμ² (α/2π) [(z² + (1−z)²) q⊥² + m_e²] / (z(1−z) μ⁴) · dΓ_γ/dy |_{Q → Q − μ²/y},

with q⊥² = z(1−z)(μ² − ξk⁴Δ_z) − m_e², Δ_z = S_γ − S_e(z³ + (1−z)³) > 0, k = yp. Because μ² > 0 always (the photon is more
subluminal than any e⁺e⁻ pair), there is no resonant pole and photons cannot decay. The z integral runs over
v = ln(z/(1−z)), because the threshold opens at very asymmetric splits (one lepton with z ≲ 10⁻⁴).

**Threshold checks** (independent of the kit's threshold scan):

| channel | log₁₀ E_th at a = l_P, this calculation | kit value | fraction at threshold |
|---|---|---|---|
| N → Nπ | 19.67352 | 19.6735 | 0.89137 (kit 0.8914) |
| N → N e⁺e⁻ | 19.04575 | 19.0458 | – |

**Rate ratios** (nominal photon kernel; pion with nominal / point-like / G⁴ form factors):

| E/E_th | Γ_ee/Γ_γ | Γ_π/Γ_γ nominal | Γ_π/Γ_γ point-like pion | Γ_π/Γ_γ G⁴ pion |
|---|---|---|---|---|
| 1.02 | 4.26e-10 | – | – | – |
| 1.03 | 2.44e-07 | – | – | – |
| 1.05 | 2.68e-06 | – | – | – |
| 1.1 | 1.39e-05 | – | – | – |
| 1.5 | 7.06e-05 | – | – | – |
| 2 | 8.74e-05 | – | – | – |
| 3 | 7.30e-05 | – | – | – |
| 4.3 | 5.04e-05 | – | – | – |
| 4.33 | 5.00e-05 | 0.127 | 2.03e+04 | 8.01e-07 |
| 4.5 | 4.82e-05 | 0.548 | 1.61e+05 | 2.21e-06 |
| 5 | 4.39e-05 | 0.620 | 9.80e+05 | 6.34e-07 |
| 6 | 3.89e-05 | 0.473 | 1.40e+07 | 3.37e-08 |
| 8 | 3.52e-05 | 0.351 | 1.06e+09 | 2.80e-10 |
| 10 | 3.41e-05 | 0.318 | 3.46e+10 | 7.28e-12 |
| 15 | – | 0.300 | 2.15e+13 | 1.05e-14 |
| 20 | – | 0.297 | 2.13e+15 | 1.05e-16 |
| 30 | – | 0.295 | 1.39e+18 | 1.59e-19 |

Varying only the pion form factor is not a consistent bracket, because the photon would remain dipole-suppressed. The kernel brackets
below therefore vary both channels together.

![Rate, spectrum and cascade]({{artifact:art_d6b480fb-9a30-4813-bae6-1476d7cbd259}})

*Figure 2. (a) Energy-loss length of N → Nγ at a = l_P; (b) normalised photon spectra; (c) mean final nucleon energy for the
cascade (16–84 % band) versus the fixed fraction y*.*

## 3. Cascade method and checks

The cascade draws, at each step, the channel with probability Γ_c/ΣΓ and the momentum fraction from p(y|E) = (dΓ_c/dy)/Γ_c.
The absolute rate sets only the waiting distance. Cooling tables are computed by dynamic programming on a 0.001-dex energy grid
(`vc_cool.py`, photon only; `vc_cool2.py`, photon + pion up to E/E_th = 31.6, above which fixed-fraction pion steps are used),
with 500 quantiles of dΓ/dy per grid point. They are applied at the source.

**Photon-only cascade** (`18_vc_checks.py`, 10⁴ cascades per row; distances at a = l_P):

| E₀/E_th | mean E_f/E_th | 16 % | 84 % | mean emissions | max emissions | max energy closure error | median distance [m] | 99.9 % [m] | max [m] |
|---|---|---|---|---|---|---|---|---|---|
| 1.001 | 0.329 | 0.312 | 0.344 | 1.00 | 1 | 1.1e-16 | 0.424 | 4.10 | 6.6 |
| 1.01 | 0.348 | 0.301 | 0.392 | 1.00 | 1 | 1.1e-16 | 0.126 | 1.23 | 1.8 |
| 1.1 | 0.506 | 0.420 | 0.591 | 1.00 | 1 | 1.0e-16 | 0.030 | 0.31 | 0.4 |
| 1.5 | 0.662 | 0.384 | 0.956 | 1.53 | 2 | 3.0e-16 | 0.023 | 1.58 | 38.3 |
| 2 | 0.684 | 0.423 | 0.941 | 2.48 | 3 | 2.2e-16 | 0.032 | 1.03 | 4.2 |
| 3 | 0.705 | 0.467 | 0.921 | 4.25 | 5 | 4.4e-16 | 0.064 | 0.95 | 3.9 |
| 4.3 | 0.704 | 0.476 | 0.919 | 6.13 | 7 | 4.1e-16 | 0.242 | 1.68 | 8.0 |

- **Sampling (A).** Sampled photon fractions versus direct integration, 2×10⁵ samples in 40 bins: χ²/ndf = 39.7/39, 35.1/31, 15.3/14, 3.3/11 at E/E_th = 1.01, 1.5, 3, 4.3. Pion fractions: χ²/ndf = 27.1/39, 37.1/39, 34.0/39, 32.4/39 at E/E_th = 4.5, 6, 10, 30. Total rates from the sampling grid and from adaptive quadrature agree to 10⁻⁴.
- **Energy conservation (B).** E₀ = E_final + Σ(all emitted photon energies), including the recoil nucleon, holds to ≤ 4.4×10⁻¹⁶ per cascade. In the two-channel tables,
  nucleon + photons + energy lost to charged pions closes to 1.3×10⁻⁶. Using y as a momentum fraction neglects terms of order m²/p² ≈ 10⁻²⁰.
- **Number of emissions (C).** There is no step cap. Every emission takes at least y_min(E) > 0, so a cascade from E₀/E_th ≤ 4.3 ends after at most 7 emissions.
- **Two-channel table versus an independent Monte Carlo** (1,500 cascades each; table built with 100 quantiles):

| E₀/E_th | MC E_f | ± (MC) | table E_f | MC E_γ | table E_γ | MC E_lost | table E_lost | pions per nucleon |
|---|---|---|---|---|---|---|---|---|
| 4.5 | 0.6248 | 0.0050 | 0.6253 | 2.946 | 2.932 | 0.929 | 0.941 | 0.349 |
| 6 | 0.6380 | 0.0055 | 0.6335 | 3.436 | 3.426 | 1.926 | 1.938 | 0.593 |
| 10 | 0.6321 | 0.0059 | 0.6293 | 5.457 | 5.553 | 3.911 | 3.818 | 0.860 |
| 20 | 0.6483 | 0.0058 | 0.6498 | 11.704 | 11.677 | 7.648 | 7.672 | 0.938 |
| 30 | 0.6612 | 0.0055 | 0.6522 | 17.610 | 17.678 | 11.728 | 11.661 | 1.039 |

**Spatial consistency (point 3).** The kit's nearest sources are at 1 Mpc.
- For the 248 fit combinations within ΔD < 3.84 of the profile minimum, 99.9999 % of above-threshold nucleons are injected below E/E_th = 8.7.
- There, ℓ_loss ≤ 4.5 km at log a = −1.5, i.e. ℓ_loss/1 Mpc ≤ 1.5×10⁻¹⁹ for E/E_th − 1 > 10⁻⁴.
- Near threshold, ℓ_loss ∝ (E/E_th − 1)^(−1/2); the injected fraction with ℓ_loss/1 Mpc > 10⁻³ is ≤ 7×10⁻⁴⁰.
- The probability that any single waiting distance exceeds 1 kpc is ~10⁻⁴¹.
- Propagation losses never raise the energy per nucleon, so a nucleon cooled below threshold cannot re-enter the emitting region.
- Caveat: over the full fit grid, including fits far from the data (logR up to 20.4), up to 16 % of nucleons lie above E/E_th ≈ 140, where the elastic photon loss length exceeds 1 kpc. Those fits do not shape the profile.

**Kernel shape (D).** Mean final nucleon energy E_f/E_th of the photon cascade:

| E₀/E_th | G_D² (nominal) | point-like | G_D⁴ |
|---|---|---|---|
| 1.001 | 0.329 | 0.326 | 0.331 |
| 1.01 | 0.348 | 0.321 | 0.369 |
| 1.1 | 0.504 | 0.309 | 0.565 |
| 1.5 | 0.666 | 0.381 | 0.594 |
| 2 | 0.685 | 0.414 | 0.643 |
| 3 | 0.706 | 0.421 | 0.681 |
| 4.3 | 0.694 | 0.418 | 0.714 |

The absolute rate does not affect the final-energy distribution, as long as cooling completes near the source; the shape of
p(y|E) does. A lower emission rate does not translate into a weaker bound in a fixed direction: cooling to threshold, the least energy loss,
gives a stronger bound than the cascade.

![Cascade checks]({{artifact:art_ec2d6e2b-9d7a-4cfb-a4db-41bc7094102d}})

*Figure 3. (a) ℓ_loss / 1 Mpc versus energy for three grain sizes, with the injection range of the relevant fits shaded;
(b) distance to complete the cascade at a = l_P; (c) mean final nucleon energy for three emission kernels and for fixed y*.*

## 4. Mixed-composition fit (Auger spectrum, X_max moments, photon limits)

Each prescription is a GPU refit of all 57,750 source-model × energy-scale × grain-size combinations (`14_gpu_fit.py`).

| prescription | bound | thresholds 3.31–4.29 (earlier fixed-y* calibration) | lowest Δ above bound |
|---|---|---|---|
| Photon + pion cascade, nominal kernels (**main**) | -0.295 | -0.333 … -0.287 | 8.67 |
| Photon cascade, pion channel off | -0.295 | -0.333 … -0.287 | 8.67 |
| Photon cascade, pion as fixed fraction | -0.295 | -0.333 … -0.287 | 8.67 |
| Photon cascade, π⁰ share 0 | -0.295 | -0.333 … -0.287 | 8.67 |
| Photon cascade, π⁰ share 1 | -0.295 | -0.333 … -0.287 | 8.67 |
| Photon + pion cascade, point-like kernels | -0.500 | -0.528 … -0.492 | 3.84 |
| Photon + pion cascade, G⁴ kernels | -0.310 | -0.368 … -0.292 | 3.93 |
| Photon cascade, point-like kernel | -0.500 | -0.528 … -0.492 | 3.84 |
| Photon cascade, G_D⁴ kernel | -0.310 | -0.368 … -0.292 | 3.93 |
| Fixed fraction y* per emission (published) | -0.444 | -0.462 … -0.430 | 5.19 |
| Nucleon cooled to threshold | -0.381 | -0.391 … -0.373 | 5.83 |

ΔD near the crossing:

| log_a | full_nominal | full_pointlike | full_dipole4 | ystar | threshold |
|---|---|---|---|---|---|
| -0.7 | 1.31 | 1.29 | 1.31 | 1.38 | -1.20 |
| -0.6 | 1.72 | 1.93 | 1.73 | 1.76 | -0.74 |
| -0.5 | 2.42 | 3.84 | 2.51 | 2.15 | 1.15 |
| -0.4 | 2.81 | 9.23 | 3.01 | 5.19 | 2.77 |
| -0.3 | 3.55 | 11.25 | 3.93 | 11.27 | 8.50 |
| -0.2 | 9.01 | 11.31 | 8.37 | 11.21 | 6.33 |
| -0.1 | 11.65 | 13.25 | 11.63 | 11.70 | 11.67 |
| -0.0 | 13.20 | 15.34 | 13.28 | 13.39 | 5.83 |
| 0.1 | 15.72 | 17.89 | 15.73 | 15.69 | 12.36 |
| 0.2 | 12.64 | 18.51 | 12.83 | 12.28 | 13.05 |
| 0.3 | 8.67 | 19.75 | 8.69 | 9.13 | 20.38 |
| 0.4 | 17.43 | 25.63 | 17.39 | 21.29 | 19.42 |
| 0.5 | 27.03 | 37.60 | 27.03 | 31.46 | 11.19 |

The cascade crossing lies between the grid points −0.3 (Δ = 3.55) and −0.2 (Δ = 9.01); the conservative grid statement is ≲ 10^−0.2.
Cooling to threshold lowers D by 1.20 at log a = −0.7 (about 1.1σ for one parameter; −0.408 when measured from that minimum).

**Photon-yield bracket** (predicted photon flux scaled inside the Auger-limit penalty):

| photon-yield factor in penalty | cascade | fixed y* |
|---|---|---|
| none (constraint removed) | -0.293 | -0.264 |
| ×0.5 | -0.293 | -0.377 |
| ×1 | -0.295 | -0.444 |
| ×2 | -0.375 | -0.504 |

At the profile minima the penalty is ≤ 0.007, but the fits sit close to the limit (F(>10 EeV)/limit = 0.87–0.97 for the cascade at log a = −0.3 … −0.2).

## 5. Fit variants under the cascade (CPU fitter `10_mixed_fit.py`)

| variant | ndf | p (no lattice) | bound, fixed y* (published) | bound, cascade | min Δ | at log a |
|---|---|---|---|---|---|---|
| EPOS-LHC (primary) | 27 | 0.024 | -0.44 | -0.295 | 0.00 | -1.4 |
| Sibyll 2.1 | 27 | 0.000 | -0.93 | -0.872 | -0.01 | -1.4 |
| QGSJetII-04 | 27 | 0.000 | -0.95 | -0.876 | -0.04 | -1.4 |
| EPOS-LHC, fit from 10^19.0 eV | 16 | 0.014 | -0.37 | +0.166 | -0.76 | -0.1 |
| EPOS-LHC, <Xmax> only | 18 | 0.190 | -0.82 | -0.640 | -0.01 | -1.4 |
| EPOS-LHC, Xmax +1 sigma_sys | 27 | 0.000 | -0.87 | -0.832 | 0.02 | -1.5 |
| EPOS-LHC, Xmax -1 sigma_sys | 27 | 0.168 | -0.39 | -0.270 | -0.00 | -1.4 |

- **Cross-check:** the EPOS-LHC CPU run reproduces the GPU profile (difference ≤ 5×10⁻⁴) and its crossing. D without a lattice is identical to the earlier fits for every variant.
- **Acceptable variants** (no-lattice p ≥ 0.01; EPOS-LHC, fit from 10^19.0 eV, ⟨X_max⟩ only, X_max − 1σ_sys) span −0.64 … +0.17.
- **Fit from 10^19.0 eV:** its profile is flat up to log a = +0.1 (minimum Δ = −0.76 at −0.1, not significant) and excluded from +0.2.

## 6. Pseudo-data calibration of the main bound

200 pseudo-datasets per hypothesis, generated from the cascade's own real-data best fit, refit over the 6,728 combinations with
ΔD < 50 (`14_gpu_fit.py run`; analysis `13_toys_analyse.py`).

- **No lattice:** the crossing has median -0.42, 68 % range -0.54 … -0.29, and 95 % range -0.68 … +0.26.
- **Observed:** -0.295, at the 82th percentile.

| true log a | ntoy | P(t ≥ 3.84) | t95 | crossing at t95 |
|---|---|---|---|---|
| -0.5 | 200 | 2.5 ± 1.1 % | 3.29 | -0.335 |
| -0.4 | 200 | 7.0 ± 1.8 % | 4.12 | -0.290 |
| -0.3 | 200 | 9.5 ± 2.1 % | 4.59 | -0.281 |
| -0.2 | 200 | 12.0 ± 2.3 % | 4.86 | -0.276 |

Near the bound the nominal threshold 3.84 excludes the true value more often than 5 %. Using the calibrated threshold at the
hypothesis being tested (t95 = 4.59 at −0.3; Δ(−0.3) = 3.55 is allowed, Δ(−0.2) = 9.01 > 4.86 is excluded) gives a calibrated
bound of about −0.28.

## 7. Pure-composition bounds (CRPropa propagation, `05_analyse.py --cool full`)

The rerun with the fixed fraction and the new scripts reproduces all 900 stored bounds exactly. The `ystar_dp` validation mode (a cascade table with
every emission at y*) agrees with the direct code to a median of −0.001 dex; the largest difference is 0.08 dex, from tabulation and binning.

Species carrying all of the flux (spectrum-viable source models):

| species | viable models | best, fixed y* | strongest, fixed y* | weakest, fixed y* | best, cascade | strongest, cascade | weakest, cascade | threshold floor |
|---|---|---|---|---|---|---|---|---|
| p | 15 | -2.2 | -3.7 | -2.0 | -2.1 | -3.5 | -1.9 | -2.0 |
| He | 14 | -2.2 | -3.5 | -1.9 | -2.0 | -3.3 | -1.9 | -0.8 |
| N | 20 | -3.2 | -3.9 | -2.0 | -2.8 | -3.9 | -1.8 | +0.3 |
| Si | 38 | -3.7 | -3.7 | +0.9 | -3.6 | -3.6 | +0.9 | +0.9 |
| Fe | 1 | +1.4 | +1.4 | +1.4 | +1.4 | +1.4 | +1.4 | +1.5 |

Species carrying 10 % of the flux (one-sided criterion):

| species | strongest, fixed y* | weakest, fixed y* | strongest, cascade | weakest, cascade |
|---|---|---|---|---|
| p | -4.4 | -1.2 | -5.4 | -1.2 |
| He | -4.7 | -1.2 | -5.3 | -1.1 |
| N | -5.0 | +1.2 | -5.4 | +1.2 |
| Si | -5.2 | +1.8 | -5.5 | +1.8 |
| Fe | -5.2 | +2.4 | -5.5 | +2.4 |

The strongest 10 % values tighten because, for the hardest source models (γ = 1, rigidity cutoff 10^21.75–10^22 V), most
emissions above the pion threshold are now photons. The fixed-fraction scheme sent all of them to pions, losing two thirds of
the pion energy to charged pions.

## 8. Limitations

- **Rates:** tree-level, exclusive-channel estimates. Δ(1232), multi-pion and deep-inelastic channels enter only through the
  form-factor brackets (point-like … G⁴), which move the main bound between −0.50 and −0.31.
- **Pions:** the lattice dispersion of emitted pions before they decay is ignored, as are the n/p and π±/π⁰ differences in mass and S.
- **Pairs:** only the transverse virtual-photon term is kept.
- **Above E/E_th = 31.6:** fixed-fraction pion steps; the fits that shape the profile inject essentially nothing there.
- **Nuclei:** treated as superpositions of nucleons; coherent emission is not considered.
- **Grid:** the bound is interpolated on a 0.1-dex grain grid.
- **Calibration scope:** the calibration is for the main prescription with EPOS-LHC only.

## 9. Files

| file | content |
|---|---|
| `vc_pion_pair.py` | pion and pair emission rates, threshold checks |
| `vc_cool2.py` | photon + pion cooling tables |
| `17_export_from_matrices.py` | exports with `--cool full`, `--kernel`, `--pion`, `--pi0-share` |
| `05_analyse.py` | pure-composition analysis with `--cool {ystar, ystar_dp, rate, full}` |
| `14_gpu_fit.py` | GPU fitter with `--ph-scale`; hypotheses set the seeds |
| `18_vc_checks.py` | sampling, closure, step-count, loss-length and kernel checks |
| `results_vc/` | `vc_all_prescriptions_*.csv`, `vc_variants_cascade*.csv`, `vc_photon_yield_*.csv`, `calibration_cascade/`, check tables, figures |
| `results_followup_cascade/` | pure-composition bounds and viable-model summary with the cascade |

## References

- P. Gagnon and G. D. Moore, Phys. Rev. D 70, 065002 (2004).
- Pierre Auger Collaboration, photon search, JCAP 05 (2023) 021, arXiv:2209.05926.
- M. M. Pavan, R. A. Arndt, I. I. Strakovsky and R. L. Workman, Determination of the pion-nucleon coupling constant in the VPI/GW analysis, Phys. Scripta T87, 65 (2000), arXiv:nucl-th/9910040.
- V. Bernard, L. Elouadrhiri and U.-G. Meißner, Axial structure of the nucleon, J. Phys. G 28 (2002) R1, arXiv:hep-ph/0107088.
