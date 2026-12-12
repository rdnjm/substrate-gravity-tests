# Review round 2: follow-up computations (11 Dec 2026)

> **Status (12 Dec 2026):** items that were open in this summary are now done: the X_max nuisance profile is closed (−0.28 for the main model), the Sachs-kernel and inelastic (item 5) refits are done, and the calibration was rerun for the new main model (800 pseudo-datasets per hypothesis plus alternative truths). The main bound is now −0.373; see `lattice_uhecr_inelastic_results.md`.


*Lattice grain-size bounds from UHECR — responses to review points 2–8. CPU work on 11 Dec, 10:15–11:20 local; no GPU used.
Main results note: `lattice_uhecr_cascade_results.md`.*

## Summary

| review point | what was done | outcome |
|---|---|---|
| 2 — fit robustness | ΔD split into spectrum / ⟨X_max⟩ / σ(X_max) for every variant; X_max scale profiled as a nuisance | The −0.76 improvement in the 10^19.0 eV fit is 0.87σ (p = 0.38). σ(X_max) favours a lattice in the main fit. The X_max nuisance profile is **not closed** (preferred shift at the −1σ grid edge); provisional crossing −0.27 |
| 3 — emission kernel | \|t\| distribution at emission; elastic kernel with measured Sachs form factors; inelastic thresholds | Emission sits at \|t\| ≈ 0.2–1.9 GeV² (median 0.7). The physical elastic kernel gives final energies within −0.02…+0.05 E_th (sampled P0 rows: proton −0.011…+0.027, neutron −0.018…+0.052) of the nominal kernel. The point-like bracket is unphysical for elastic emission. Inelastic channels open at E/E_th = 1.195 (Δ) to 1.56 (W = 2 GeV) |
| 4 — calibration | not run (GPU deferred) | 1,000 pseudo-datasets per hypothesis plus alternative-nuisance truths still to do (~11 h GPU) |
| 5 — pion channel | share of predicted observed counts and photon flux coming from nucleons injected above the pion threshold and above 31.6 E_th | ≤ 8.6×10⁻⁶ of counts; ≤ 1.5 % of the photon flux above 10 EeV; 0 counts from above 31.6 |
| 6 — pair emission | bounding argument only | Even 100× the computed rate is ≤ 1 % of emissions; the conclusion is stated as "negligible within the approximation used" |
| 8 — residuals | quantile convergence; new exact Monte Carlo at the worst energies | 500 → 2,000 quantiles changes E_f by ≤ 7×10⁻⁴; combined pulls +1.26σ and −0.64σ |

## Point 2 — what the fit variants are constraining

Profile minimum and its significance for each variant under the cascade (fine + coarse grids, log a = −1.5 … +0.5):

| variant | D (no lattice) | spectrum | ⟨X_max⟩ | σ(X_max) | min ΔD | at log a | σ | p |
|---|---|---|---|---|---|---|---|---|
| EPOS-LHC (primary) | 43.37 | 13.61 | 12.48 | 17.28 | +0.000 | -1.4 | 0.00 | 1.00 |
| Sibyll 2.1 | 84.26 | 15.83 | 31.68 | 36.75 | -0.011 | -1.4 | 0.11 | 0.92 |
| QGSJetII-04 | 145.77 | 16.76 | 48.62 | 80.39 | -0.041 | -1.4 | 0.20 | 0.84 |
| EPOS-LHC, fit from 10^19.0 eV | 30.78 | 12.26 | 8.93 | 9.59 | -0.760 | -0.1 | 0.87 | 0.38 |
| EPOS-LHC, ⟨X_max⟩ only | 23.01 | 13.16 | 9.85 | 0.00 | -0.010 | -1.4 | 0.10 | 0.92 |
| EPOS-LHC, X_max +1σ_sys | 69.65 | 13.78 | 23.58 | 32.29 | +0.019 | -1.5 | 0.00 | 1.00 |
| EPOS-LHC, X_max −1σ_sys | 33.94 | 13.98 | 6.89 | 13.08 | -0.002 | -1.4 | 0.04 | 0.97 |

Breakdown of ΔD (relative to the best no-lattice fit) near the bound:

| variant | log a | ΔD | Δ spectrum | Δ ⟨X_max⟩ | Δ σ(X_max) | γ | log R | energy scale |
|---|---|---|---|---|---|---|---|---|
| EPOS-LHC (primary) | -0.4 | 2.81 | +3.24 | +1.53 | -1.96 | 0.8 | 18.75 | 1.140 |
| EPOS-LHC (primary) | -0.3 | 3.55 | +2.89 | +2.30 | -1.64 | 0.8 | 18.75 | 1.140 |
| EPOS-LHC (primary) | -0.2 | 9.01 | +8.62 | +3.74 | -3.34 | 0.7 | 18.70 | 1.140 |
| EPOS-LHC (primary) | -0.1 | 11.65 | +8.23 | +9.44 | -6.02 | -0.5 | 18.35 | 1.140 |
| EPOS-LHC (primary) | +0.0 | 13.20 | +9.64 | +9.24 | -5.67 | -1.0 | 18.30 | 1.140 |
| EPOS-LHC, fit from 10^19.0 eV | -0.4 | 0.54 | +0.76 | -0.21 | -0.01 | 0.5 | 18.70 | 1.140 |
| EPOS-LHC, fit from 10^19.0 eV | -0.3 | -0.64 | -0.67 | -0.01 | +0.03 | 0.5 | 18.70 | 1.140 |
| EPOS-LHC, fit from 10^19.0 eV | -0.2 | 0.80 | +0.81 | +0.62 | -0.63 | 0.4 | 18.65 | 1.140 |
| EPOS-LHC, fit from 10^19.0 eV | -0.1 | -0.76 | +0.98 | -2.09 | +0.34 | 0.6 | 18.85 | 1.000 |
| EPOS-LHC, fit from 10^19.0 eV | +0.0 | -0.63 | +1.90 | -2.24 | -0.29 | 0.5 | 18.80 | 1.000 |
| EPOS-LHC, ⟨X_max⟩ only | -0.4 | 7.84 | +3.65 | +4.19 | +0.00 | 0.8 | 18.75 | 1.140 |
| EPOS-LHC, ⟨X_max⟩ only | -0.3 | 8.27 | +3.30 | +4.96 | +0.00 | 0.8 | 18.75 | 1.140 |
| EPOS-LHC, ⟨X_max⟩ only | -0.2 | 15.43 | +9.05 | +6.39 | +0.00 | 0.7 | 18.70 | 1.140 |
| EPOS-LHC, ⟨X_max⟩ only | -0.1 | 19.64 | +8.05 | +11.60 | +0.00 | -0.4 | 18.40 | 1.000 |
| EPOS-LHC, ⟨X_max⟩ only | +0.0 | 20.87 | +5.99 | +14.88 | +0.00 | -0.5 | 18.35 | 1.000 |
| EPOS-LHC, X_max −1σ_sys | -0.4 | 2.47 | +2.97 | +0.66 | -1.16 | 1.1 | 18.75 | 1.140 |
| EPOS-LHC, X_max −1σ_sys | -0.3 | 3.24 | +3.16 | +0.93 | -0.85 | 1.1 | 18.75 | 1.140 |
| EPOS-LHC, X_max −1σ_sys | -0.2 | 5.23 | +4.51 | +1.26 | -0.54 | 1.1 | 18.75 | 1.140 |
| EPOS-LHC, X_max −1σ_sys | -0.1 | 9.47 | +7.87 | +1.78 | -0.18 | 1.1 | 18.75 | 1.140 |
| EPOS-LHC, X_max −1σ_sys | +0.0 | 16.57 | +8.39 | +4.02 | +4.16 | 1.0 | 18.70 | 1.000 |

What this shows:
- **Main fit:** the exclusion comes from the spectrum and ⟨X_max⟩. σ(X_max) pulls the other way, so removing it (the ⟨X_max⟩-only variant) strengthens the bound to −0.64.
- **Fit from 10^19.0 eV:** without the 10^18.7–19.0 eV bins the spectrum term is weak, and ⟨X_max⟩ improves with a lattice at log a = −0.1 … 0. Its lattice-favouring minimum (ΔD = −0.76) is not significant.
- **Nature of the variants:** they weight the same data differently or shift the X_max scale. They are not independent astrophysical models. The paper should give the primary result (calibrated ≈ 10^−0.28 l_P) and the robustness range (up to 10^+0.17 l_P) at the same prominence.

**X_max scale as a nuisance parameter.** For each grain size, D(a, s) + s² is minimised over the shift s ∈ {−1, −0.5, 0, +0.5, +1} σ_sys, with parabolic interpolation in s:

| log a | ΔD at s = 0 | ΔD profiled | preferred s |
|---|---|---|---|
| -0.8 | 0.71 | 0.73 | -0.98 |
| -0.7 | 1.31 | 1.23 | -0.93 |
| -0.6 | 1.72 | 1.59 | -0.97 |
| -0.5 | 2.42 | 2.01 | -1.00 |
| -0.4 | 2.81 | 2.48 | -1.00 |
| -0.3 | 3.55 | 3.25 | -1.00 |
| -0.2 | 9.01 | 5.23 | -1.00 |
| -0.1 | 11.65 | 9.47 | -1.00 |
| +0.0 | 13.20 | 15.76 | -0.73 |
| +0.1 | 15.72 | 16.37 | -0.68 |
| +0.2 | 12.64 | 16.35 | -0.64 |
| +0.3 | 8.67 | 15.23 | -0.51 |

The preferred shift sits at the edge of the grid (−1σ_sys) for all grain sizes up to −0.1, and the no-lattice D falls from 43.37 to 34.95 including the penalty. The profile is therefore **not converged**. Fits at −1.5σ and −2σ (about 45 min of CPU) are needed before this crossing (provisionally −0.27) can be quoted.

## Point 3 — emission kernel

**Momentum transfer at emission** (best fit at log a = −0.3: γ = 0.8, log R = 18.75, mostly He and N; 20,985 emissions from 20,000 cascades; no pion emissions occur). Quantiles of \|t\| in GeV²:

| weighting | 5 % | 16 % | 50 % | 84 % | 95 % |
|---|---|---|---|---|---|
| per emission | 0.23 | 0.36 | 0.70 | 1.30 | 1.93 |
| energy-loss weighted | 0.25 | 0.40 | 0.79 | 1.43 | 2.14 |

**Elastic kernel with measured form factors.** The equivalent-photon form for an elastic nucleon (Budnev et al., Phys. Rep. 15 (1975) 181) gives

dΓ/dy = α[2(1−y)k⊥² D + y²(k⊥² + y²m²) C] / (2E y²(1−y)), D = (4m²G_E² + \|t\|G_M²)/(4m² + \|t\|), C = G_M².

It reduces exactly to the nominal formula for D = C = 1 (checked to 2×10⁻¹⁶). G_E and G_M come from the BBBA05 fit
(Bradford, Bodek, Budd & Arrington, arXiv:hep-ex/0602017, Table 1), whose data cover the relevant \|t\| range. At \|t\| = 1 GeV²
the proton weights are D = 0.075 and C = 0.243, against G_D² = 0.030 in the nominal kernel. The rate is therefore higher,
but the spectral shape changes little.

Mean final nucleon energy E_f/E_th, photon cascade (tables with 500 quantiles; point-like and G_D⁴ from the earlier Monte Carlo):

| E₀/E_th | nominal (point Dirac × G_D²) | Sachs, proton | Sachs, neutron | point-like | G_D⁴ |
|---|---|---|---|---|---|
| 1.001 | 0.326 | 0.326 | 0.326 | 0.326 | 0.331 |
| 1.01 | 0.347 | 0.346 | 0.347 | 0.321 | 0.369 |
| 1.1 | 0.505 | 0.499 | 0.500 | 0.309 | 0.565 |
| 1.5 | 0.664 | 0.691 | 0.715 | 0.381 | 0.594 |
| 2 | 0.681 | 0.703 | 0.725 | 0.414 | 0.643 |
| 3 | 0.706 | 0.698 | 0.688 | 0.421 | 0.681 |
| 4.3 | 0.701 | 0.690 | 0.685 | 0.418 | 0.714 |

The physical elastic kernel stays within −0.02…+0.05 E_th of the nominal one, whereas the point-like kernel lowers final energies to
0.31–0.42. The point-like value (−0.50) should therefore not be presented as an elastic uncertainty. The bound with the Sachs
kernel still needs exports (about 1 h of CPU) and a GPU refit (about 15 min).

**Inelastic thresholds** (same kinematics with an excited final state of mass W; its lattice coefficient is unknown, so two values are shown):

| final_state | E/E_th at threshold (S_X = S_p) | (S_X = S_π) | photon fraction at threshold |
|---|---|---|---|
| Δ(1232) | 1.1949 | 1.1947 | 0.7188 |
| W = 1.5 GeV | 1.3383 | 1.3382 | 0.7320 |
| W = 2 GeV | 1.5644 | 1.5643 | 0.7420 |

Inelastic emission opens well inside the injected range that shapes the profile (E/E_th up to 8.7) and is nearly independent of the
excited state's lattice coefficient. At \|t\| ≈ 0.2–2 GeV², inelastic electron–nucleon scattering is comparable to elastic, so
this is the main open piece of emission physics (item 5, not yet approved).

## Point 5 — pion channel and the cut-over at 31.6 E_th

Largest share, over the 25 (grain size, source model) pairs within ΔD < 3.84 of the profile at
log a = −0.5 … −0.2, of predicted quantities that come from nucleons injected above the pion threshold (per species, so independent of composition weights):

| species | counts, total | counts, worst bin | counts above 31.6 | γ >10 EeV (s=0.88) | γ >10 EeV (s=1) | γ >10 EeV (s=1.14) |
|---|---|---|---|---|---|---|
| Fe | 2.46e-10 | 4.85e-10 | 0.00e+00 | 1.37e-06 | 2.91e-07 | 1.06e-07 |
| He | 2.81e-10 | 7.20e-10 | 0.00e+00 | 4.75e-06 | 1.03e-06 | 3.78e-07 |
| N | 5.03e-10 | 1.03e-09 | 0.00e+00 | 4.75e-06 | 1.03e-06 | 3.78e-07 |
| Si | 8.53e-10 | 1.54e-09 | 0.00e+00 | 4.75e-06 | 1.03e-06 | 3.78e-07 |
| p | 8.55e-06 | 3.77e-05 | 0.00e+00 | 1.53e-02 | 3.95e-03 | 1.55e-03 |

- **Answer to the reviewer's two questions:** pion emission matters for a sufficiently energetic nucleon (Γ_π/Γ_γ = 0.13–0.62 above threshold), but not for the nucleons that dominate the fit.
- **Higher photon thresholds:** the share coming from the pion region depends on the energy scale. Above 20 EeV, the median share is 0.87–1.00 at energy scales 0.877 and 1, but 10⁻⁶ (nuclei) to 0.10 (protons) at 1.14; above 40 EeV it is ≈ 1 at all three. The fluxes above 20 and 40 EeV are 6×10⁻⁹ to 1.7×10⁻² times the flux above 10 EeV. The quantity that matters for the photon constraint is the pion-region photon flux expressed in units of the flux above 10 EeV: at most 6.1×10⁻³ above 20 EeV and 6.5×10⁻⁴ above 40 EeV, for every species and energy scale (`pion_photon_fraction_by_escale.csv`).

## Point 6 — pair emission

Γ_ee/Γ_γ ≤ 9×10⁻⁵ from the factorised leading-order calculation, keeping only the transverse virtual-photon term.

**Not computed:** the longitudinal and endpoint contributions.

**Bounding argument:** even if they raised the rate 100-fold, pair emission would be ≤ 1 % of emissions. A factor 2 in photon yield moves the bound by ≤ 0.08 dex.

**Stated conclusion:** pair emission is negligible within the approximation used.

## Point 8 — numerical residuals

Mean final energy versus number of quantiles in the two-channel tables:

| E₀/E_th | 100 quantiles | 500 | 2,000 |
|---|---|---|---|
| 1.5 | 0.66647 | 0.66355 | 0.66350 |
| 2 | 0.68047 | 0.68131 | 0.68058 |
| 3 | 0.70542 | 0.70587 | 0.70575 |
| 4.5 | 0.62534 | 0.62531 | 0.62531 |
| 6 | 0.63348 | 0.63305 | 0.63313 |
| 10 | 0.62933 | 0.62901 | 0.62897 |
| 20 | 0.64976 | 0.64920 | 0.64918 |
| 30 | 0.65219 | 0.65282 | 0.65293 |

Exact Monte Carlo against the 2,000-quantile table (earlier 1,500 cascades combined with 6,000 new ones):

| E₀/E_th | MC (1,500) | ± | MC (6,000) | ±  | combined | ±   | table | pull |
|---|---|---|---|---|---|---|---|---|
| 10 | 0.6321 | 0.0059 | 0.6323 | 0.0029 | 0.6322 | 0.0026 | 0.6290 | +1.26 |
| 30 | 0.6612 | 0.0055 | 0.6487 | 0.0029 | 0.6513 | 0.0025 | 0.6529 | -0.64 |

The earlier +1.6σ at E₀/E_th = 30 changed sign in the larger sample. The residuals are consistent with Monte Carlo fluctuation, and
discretisation contributes ≤ 7×10⁻⁴.

These checks validate the numerics of the cascade. They do not validate the effective emission interaction itself (point 8 of the review).

## Still to do

1. **GPU:**
   - calibration with 1,000 pseudo-datasets per hypothesis, plus truths at alternative nuisance values (about 11 h)
   - refit with the Sachs elastic kernel (about 15 min)
2. **CPU:**
   - X_max fits at −1.5σ and −2σ to close the nuisance profile (about 45 min)
   - Sachs-kernel exports (about 1 h)
3. **Item 5 (inelastic N → Xγ):** Δ(1232) and resonance continuum from measured structure functions; about a day of work plus 1–2 h of CPU. Not yet approved.
4. **Paper text** for review points 2–8.

## Files

`variant_summary.csv`, `variant_components.csv`, `xmax_nuisance_profile.csv`, `t_distribution_samples.csv.gz`,
`kernel_sachs_final_energy.csv`, `pion_flux_fraction.csv`, `pion_photon_fraction_by_escale.csv`, `table_quantile_convergence.csv`, `mc_vs_table_combined.csv`;
scripts `variant_diag.py`, `pion_flux_fraction.py`; Sachs option in `vc_cool.py` (`SACHS = "p"` or `"n"`).

## References

- V. M. Budnev, I. F. Ginzburg, G. V. Meledin and V. G. Serbo, The two-photon particle production mechanism, Phys. Rep. 15 (1975) 181–282, doi:10.1016/0370-1573(75)90009-5. Bibliographic details verified; the elastic D and C weights are quoted from the standard equivalent-photon form and have not yet been checked against the paper's equations.
- R. Bradford, A. Bodek, H. Budd and J. Arrington, arXiv:hep-ex/0602017 (BBBA05 form factors, Table 1 read from the paper).
