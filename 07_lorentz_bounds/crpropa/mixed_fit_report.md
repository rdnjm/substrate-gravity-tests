# Mixed-composition fit of the Auger spectrum and Xmax moments with the lattice term (6 Dec 2026)

![Mixed-composition fit with the lattice term](../../figures/uhecr_lattice_mixed_fit.png)

## Summary

The Auger SD spectrum above 10^18.7 eV and the FD ⟨Xmax⟩ and σ(Xmax) were fitted with a mixed composition. The model has a
single source population with five injected species (p, He, N, Si, Fe) at free fractions, a power-law spectrum with a
rigidity cutoff, and propagation with CRPropa 3.3.1. The fit was done with and without the lattice term (all four vacuum
emission channels, exact γγ → e⁺e⁻ threshold), profiling over the source parameters and the energy scale.

- **No lattice term improves the fit** in any configuration.
- **EPOS-LHC (the model that fits best):** Δ(−2 ln L) = 3.84 is crossed at log10(a/l_P) = **−0.44**, and every grain size
  above −0.4 is excluded: **a ≲ 10^−0.4 l_P**.
- **EPOS-LHC variants with an acceptable Lorentz-invariant fit** (p > 0.01): −0.82 to −0.37.
- **Sibyll 2.1 and QGSJetII-04:** −0.93 and −0.95, but their Lorentz-invariant fits are poor (p < 0.001), as in Auger's own
  combined fit, so these are conditional.

This is 1.9 dex stronger than the composition-free floor (a ≲ 10^1.5 l_P, any composition up to iron) and requires no single
assumed composition. It is weaker than the single-species proton bounds, because the data prefer intermediate masses at the
highest energies.

## Inputs

- **Spectrum:** PRD 102 062005 (arXiv:2008.06486) Table VI, Ncorr in 17 bins with centre ≥ 10^18.75 eV; Poisson deviance.
  Ncorr = J ΔE × 60 400 km² sr yr, verified to < 0.5 % below 10^19.9 eV.
- **Xmax:** PRD 90 122005 (arXiv:1409.4809) Table IV, ⟨Xmax⟩ and σ(Xmax) in 9 bins from 10^18.7 eV (last bin
  [10^19.5, ∞)); Gaussian with statistical errors; systematic shifts tested as variants.
- **⟨lnA⟩, Var(lnA) → ⟨Xmax⟩, σ(Xmax):**
  - parametrisation of JCAP 02 (2013) 026 (arXiv:1301.6637), Eqs. 2.6–2.9;
  - EPOS-LHC and QGSJetII-04 parameters from the Auger ICRC 2013 contribution (arXiv:1307.5059, Tables 1–2);
  - Sibyll 2.1 parameters from arXiv:1301.6637 (Tables 1–2).
- **Benchmark:** Auger combined fit, JCAP 04 (2017) 038 (arXiv:1612.07155): EPOS-LHC γ = 0.96, log10(R/V) = 18.68,
  He/N-dominated. That fit uses full Xmax distributions, other photon backgrounds and SimProp/CRPropa variants.
- **Propagation:** the existing CRPropa runs (3.0 M primaries). Each arrival carries lnA from its particle ID. With the
  lattice term, nucleons above the lowest open threshold cool at the source, as in the earlier analyses. Photons use the
  exact-threshold tables (`em_tables_asym.npz`).
- **Source models:** Q(E₀) ∝ E₀^−γ f_cut(E₀/ZR), with the broken-exponential cutoff of arXiv:1612.07155 Eq. 2.2 and no
  source evolution. Grids:
  - coarse: γ = −1.5 … 2.5 (step 0.5) × log10(R/V) = 18.0 … 20.4 (step 0.1), 225 models;
  - fine: γ = −0.5 … 2.0 (step 0.1) × log10(R/V) = 18.3 … 19.5 (step 0.05), 650 models.

  Each grain size uses the minimum over both grids and over the energy scale s ∈ {1/1.14, 1, 1.14}.
- **Photon constraint:** the integral photon flux above 10/20/40 EeV of the fitted model must stay below the Auger SD
  α = 2 limits (arXiv:2209.05926), imposed as a steep penalty.
- **Free parameters:** the five fractions (non-negative, defined at E₀ = 10^18 eV as in Auger's fit), with γ, R and s
  profiled.

## Results

| configuration | D_LI / ndf | p (χ² approx.) | LI best fit | f_p / f_He / f_N / f_Si / f_Fe (LI) | Δ = 3.84 crossing | excluded above |
|---|---|---|---|---|---|---|
| EPOS-LHC (primary) | 43.4 / 27.0 | 0.024 | γ 1, log R 18.85, s 1 | 0.22 / 0.16 / 0.56 / 0.06 / 0.00 | -0.44 | -0.4 |
| Sibyll 2.1 | 84.3 / 27.0 | 0.000 | γ 0.6, log R 18.9, s 1 | 0.30 / 0.00 / 0.68 / 0.02 / 0.00 | -0.93 | -0.9 |
| QGSJetII-04 | 145.8 / 27.0 | 0.000 | γ 0.5, log R 18.85, s 1 | 0.47 / 0.06 / 0.46 / 0.01 / 0.00 | -0.95 | -0.9 |
| EPOS-LHC, fit from 10^19.0 eV | 30.8 / 16.0 | 0.014 | γ 0.6, log R 18.7, s 1.14 | 0.23 / 0.52 / 0.24 / 0.01 / 0.00 | -0.37 | -0.3 |
| EPOS-LHC, <Xmax> only | 23.0 / 18.0 | 0.190 | γ 1, log R 18.9, s 1 | 0.29 / 0.00 / 0.65 / 0.06 / 0.00 | -0.82 | -0.8 |
| EPOS-LHC, Xmax +1 sigma_sys | 69.7 / 27.0 | 0.000 | γ 0.8, log R 18.9, s 1 | 0.29 / 0.00 / 0.67 / 0.03 / 0.00 | -0.87 | -0.8 |
| EPOS-LHC, Xmax -1 sigma_sys | 33.9 / 27.0 | 0.168 | γ 1.2, log R 18.85, s 1 | 0.14 / 0.14 / 0.61 / 0.11 / 0.00 | -0.39 | -0.3 |

**Primary configuration (EPOS-LHC), Lorentz-invariant best fit.** γ = 1, log10(R/V) = 18.85, s = 1,
fractions p 0.22, He 0.16, N 0.56, Si 0.06, Fe 0.00; D = 43.4 (spectrum
13.6, ⟨Xmax⟩ 12.5, σ(Xmax) 17.3). This is close to Auger's benchmark (γ = 0.96, log R = 18.68).

**Mechanism of the exclusion.** As a grows, the observed nucleons above the N → Nγ threshold must come from elsewhere, and
the fit moves to harder, lower-cutoff and lighter sources:
- at log a = −0.5: γ = 0.8, log R = 18.75, s = 1.14, Δ = 2.15;
- at −0.4: γ = 0.7, log R = 18.7, Δ = 5.19, with the spectrum deviance rising from 13.6 to 19.8;
- at −0.3 and above, the best fits switch to very hard proton/helium sources (γ ≈ −0.5, log R ≈ 18.35). These no longer
  reproduce the rise of ⟨Xmax⟩ with energy (Δ ≥ 11).

**Checks:**
- *Closure on Asimov data* (data generated from the EPOS-LHC best fit, subset of 66 source models, s = 1): the true model
  gives D = 0.00. The expected Δ crosses 3.84 between log a = −1.0 (Δ = 0.05) and −0.7 (Δ = 11.7). With data generated at
  log a = 0, the minimum returns at 0 (D = 0) and the Lorentz-invariant fit is only 1.9 worse. With this much source
  freedom, a lattice at a ≈ l_P would therefore not be clearly distinguishable from no lattice using data of this kind. The
  observed exclusion at log a ≥ −0.4 comes from the particular shape of the Auger data, not from an expected large
  sensitivity there.
- *Grid resolution:* the coarse grid alone gives −0.77; the fine grid moves the crossing to −0.44. Above the bound, best
  fits at grid edges have Δ ≥ 9.1 (primary) and ≥ 13.8 in the variants with acceptable fits. The exclusion above the bound
  therefore assumes γ ≥ −1.5 and log R ≥ 18.0, the range Auger also used.
- *Export accuracy* (`tests/test_mixed_export.py`, mock runs): Lorentz-invariant spectra agree with the per-event
  computation to ≤ 0.16 %; with the lattice term, the 0.1-dex bins agree to ≤ 1.7 % and the totals to ≤ 2 × 10⁻⁴; photon
  integrals agree exactly; ⟨lnA⟩ and Var(lnA) agree to ≤ 0.002.

## Caveats

- Xmax enters through its first two moments and a parametrisation, not full distributions. The EPOS-LHC parameters are the
  ICRC 2013 values (CONEX v4r37); Sibyll 2.1 is a pre-LHC model. Sibyll 2.3d values were not retrieved.
- Single source population above 10^18.7 eV; no source evolution, magnetic fields or extra component below the ankle.
- The Lorentz-invariant fit is acceptable only for EPOS-LHC (p = 0.024 nominal; 0.17 with the −1σ Xmax shift). The other
  hadronic models fit poorly, so their bounds are conditional on a model that does not describe the data well.
- Lattice treatment as before:
  - emission at the source, instantaneous, at the threshold momentum fraction;
  - pair production as Breit–Wheeler at s − Δ with the exact threshold;
  - S_γ > S_e (universal-K lattice);
  - photopion threshold shift during propagation not included.
- Ncorr (unfolded counts) treated as Poisson; the χ² p-values are approximate.

## Files

- `09_mixed_export.py`, `10_mixed_fit.py`, `11_predict.py`, `tests/test_mixed_export.py`
- data: `auger_xmax_moments_1409.4809.csv`, `xmax_lnA_parametrisation.csv`, `auger_combined_fit_benchmark_1612.07155.csv`
- results (in `results_mixed/`): `mixed_fit_summary.csv`, `mixed_fit_profiles.csv`, `fits_union_EPOS.csv.gz` (all fits of the primary
  configuration), `predictions_EPOS.npz`
- figure: [`uhecr_lattice_mixed_fit.png`](../../figures/uhecr_lattice_mixed_fit.png)
