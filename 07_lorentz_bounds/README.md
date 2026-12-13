# 07 Lorentz bounds: how coarse can a preferred-frame substrate be?

`grain_bounds.py` converts published Lorentz-invariance-violation (LIV) bounds into a largest allowed grain size `a`.
Run: `python3 grain_bounds.py` (no dependencies) and `python longrange_dispersion.py` (needs mpmath, numpy). Saved
outputs: `grain_bounds_output.txt`, `longrange_dispersion_output.txt`.

## Convention
E² = p²c² [1 + s (E/Λ_n)ⁿ], s = +1 faster than light, −1 slower. Papers differ by O(1) factors, so every grain size
is order-of-magnitude.

## Substrate models (both slow particles down)
- **A, nearest-neighbour lattice:** E = (2ħc/a) sin(pa/2ħ) → E² ≈ p²c²[1 − (pa/ħ)²/12]. Quadratic (n = 2),
  a_max = √12 ħc/Λ₂.
- **B, long-range wiring (coupling J_r = λ r^−α):** the group speed changes by δv/c = −κ (pa/ħ)^(α−2), so **n = α − 2**.
  n = 1 holds only at α = 3; for α ≥ 4 the model behaves like the lattice (n = 2). α is a free parameter of the model:
  the long-range runs used 2.5–6, the confirmation runs 3.25–3.75, and the prism test does not fix it.
  `longrange_dispersion.py` computes κ and n exactly (polylogarithm sums for the infinite chain).
  - Benchmarks: the nearest-neighbour case gives κ = 1/8, n = 2 exactly; α = 3 gives n = 1 and κ = λπ/v₀ to 0.3 %
    (κ = 0.34 for λ = 0.25, 0.59 for λ = 0.5).
  - For n = 1, a_max = ħc/(κ Λ₁).

## Results (95 % CL inputs; order of magnitude)
| Bound | Model | Max grain |
|---|---|---|
| LHAASO GRB 221009A photon time of flight, n = 1 (E_QG,1 > 10 E_Pl, abstract value; the paper body also quotes 9.3×10¹⁹ GeV = 7.6 E_Pl for the subluminal case, which gives 0.22–0.39 l_P) | B, α = 3, λ = 0.25–0.5 | 2.7–4.8×10⁻³⁶ m (0.17–0.30 l_P) |
| same data, non-integer n = α − 2 (indicative interpolation) | B, α = 3.25 / 3.5 / 3.75 | ~10⁻³², 10⁻³⁰, 10⁻²⁹ m (~3×10², 5×10⁴, 10⁶ l_P) |
| LHAASO GRB 221009A photon time of flight, n = 2 (E_QG,2 > 6×10⁻⁸ E_Pl) | A | ~9×10⁻²⁸ m |
| IceCube-170922A neutrino timing, n = 1 (M₁ > 3×10¹⁶ GeV; Ellis et al. 2019) | B, κ = 1 (α = 3 with the computed κ = 0.34–0.59: 1.1–1.9×10⁻³² m) | ~7×10⁻³³ m |
| UHECR protons (Maccione et al. 2009), generic dimension-6 bound |η| < 10⁻⁶ | A | ~6×10⁻³⁸ m (0.003 l_P) |
| UHECR protons, proton and pion both slowed nearly equally, |η| < 10⁻³ | A | ~1.8×10⁻³⁶ m (0.1 l_P). **Withdrawn, 4 Dec 2026:** Maccione et al.'s Eq. 18 (pion vacuum Cherenkov) has an extra (2y+1) factor; exactly equal coefficients allow no pion emission. A lattice gives hadrons η_π ≈ 2.1 η_p (parton suppression), where pion emission is real: pure protons a ≲ 10^−2.1 l_P; 10 % protons exclude 0.016–0.14 l_P by protons and up to 10^2.7 l_P by the photons from the emitted pions (1–14× Auger's limits); nuclei give a ≲ 10^2.6 l_P for any composition up to iron (`maccione_check.py`, `parton_vc_check.py`, `vc_photons_nuclei.py`, `uhecr_longrange_note.md` §5). **Revised 5 Dec 2026:** N → Nγ and N → Ne⁺e⁻ open 0.64 dex below pion emission; full CRPropa propagation with all channels and Auger's photon limits gives pure protons a ≲ 10^−4.0 l_P, 10 % protons ≲ 10^−3.2, iron ≲ 10^−3.2 (10 %: 10^−2.4), assuming injection above threshold (`crpropa/`). **Revised again 5 Dec 2026:** with the exact γγ → e⁺e⁻ threshold (uneven split) these become 10^−3.4, 10^−2.5, 10^−2.6 (10 %: 10^−1.8), and they follow the source cutoff (`crpropa/crpropa_followup_report.md`). **Revised 5 Dec 2026 (evening):** headline is the threshold floor from the 10^20.1 eV events, a ≲ 10^1.5 l_P (≤ Fe) or 10^−2.0 l_P (protons); with spectrum-viable sources pure protons 10^−2.2 (best fit), pure iron = floor (report §4). **Revised 6 Dec 2026:** mixed-composition fit to spectrum + Xmax (EPOS-LHC) excludes a ≳ 10^−0.4 l_P (`crpropa/mixed_fit_report.md`). **Revised 12 Dec 2026:** with the computed emission cascade including inelastic emission, a ≲ 10^−0.37 l_P (calibrated −0.40 .. −0.34; `crpropa/lattice_uhecr_inelastic_results.md`) |
| Auger subluminal photons, **only if a proton component reaches 10²⁰ eV** (Auger, JCAP 01 (2022) 023) | A / B (α = 3) | 0.4 l_P / ~10⁻¹² l_P |

Faster-than-light bounds (photon decay/splitting, KM3-230213A neutrino splitting) are listed in the output for
completeness but do **not** apply: both substrate models slow particles down. Maccione et al.'s dimension-5 bound
(10⁻³) concerns mass-suppressed CPT-even operators, not an energy-linear speed shift, so it is not used for model B.

**Verdict (revised 4 Dec).**
- Model A and model B at α = 3: grain ≲ 0.1–0.3 l_P, on the condition stated in caveat 1.
- Model B with 3 < α < 4: photon timing alone allows ~10²–10⁶ l_P (indicative). Closing it needs cosmic-ray bounds
  for non-integer n, which are not published.
- Overriding all rows: **naturalness**. Collins, Perez, Sudarsky, Urrutia & Vucetich (PRL 93, 191301 (2004), gr-qc/0403053)
  show that a Planck-scale preferred frame combined with ordinary particle interactions generates Lorentz violation
  "at the percent level" in low-energy physics unless the bare parameters are fine-tuned. A preferred-frame substrate
  of any grain size is therefore excluded unless it comes with a mechanism that protects Lorentz invariance at low
  energy. The grain bounds above apply only to substrates that have such a mechanism.

## Correction history
- 4 Dec: model B's a_max formula had κ inverted (κħc/Λ₁ → ħc/(κΛ₁)); κ is now computed rather than set to 1. n = α − 2
  replaces "n = 1"; the "α ≈ 3 from the prism test" attribution is removed. The neutrino row is re-sourced (the
  3.2×10¹⁵–3.7×10¹⁶ GeV range matched neither Laha 2019 nor Ellis et al. 2019). The composition condition and the
  naturalness argument are added.
- The first pass (3 Dec) applied faster-than-light bounds and wrongly concluded that anything coarser than the Planck
length was excluded by those. With the correct (slowing) sign, photons alone allowed ~10⁻²⁷ m for the lattice; the
cosmic-ray proton bound then closed it.

## Caveats
1. **Composition.** Two separate conditions. (a) The UHECR proton rows (Maccione et al. 2009) assume a
   proton-dominated spectrum at the highest energies. (b) The Auger photon-sector rows (JCAP 01 (2022) 023) assume a
   subdominant proton component up to 10²⁰ eV; Auger reports that constraints "depend strongly on the mass
   composition" and that without protons above 10¹⁹ eV it obtains no electromagnetic bound. If the highest-energy flux
   is heavy nuclei only, model A is bounded only by photon timing (~10⁻²⁷ m). (The top-level README's earlier
   "≳ 10¹⁹·⁵ eV" was not from either source and was replaced on 3 Dec 2026.)
- The proton is composite; the cosmic-ray bound assumes the EFT treatment of Maccione et al.
- Assumes the same grain for every species; species-dependent coefficients could loosen individual rows.
- Applies only to substrates with a preferred frame. Lorentz-invariant discreteness (causal sets) is untouched: see
  `../docs/reports/causal_set_literature_check.md`.


## crpropa/ (5 Dec 2026)

Full 1D propagation of the parton-composite lattice with all four vacuum-emission channels: run kit (CRPropa 3.3.1 in WSL/Linux; `README_RUN.md`), results in `crpropa/results/` (`summary.md`, `bounds.csv`, `scan.csv.gz`, `li_reference.csv`, `bootstrap.csv`, run logs) and the report `crpropa/crpropa_liv_report.md`. Self-tests without CRPropa: `python crpropa/tests/test_liv_physics.py`, `python crpropa/tests/test_reweighting.py`. The 942 MB of raw CRPropa output is not included; rerun with `bash run_all.sh run` (about 4 h on 14 cores).

### crpropa/ follow-up (5 Dec 2026)

`run_followup.sh` (on the existing CRPropa output) builds photon tables with the exact (`--pair asym`) and Lorentz-invariant (`--pair li`) pair-production thresholds and runs the re-analyses and the 45-model source-cutoff scan (`cutoff_sources.json`). Peak memory is about 13 GB per cutoff scan: run those one at a time on a 24 GB machine. Results: `crpropa/results_followup/`; report `crpropa/crpropa_followup_report.md`; figure `figures/uhecr_lattice_crpropa_followup.png` (`crpropa/make_followup_figure.py`).

`06_li_spectra.py` (on the CRPropa output) writes every model's Lorentz-invariant spectrum; `07_viability.py` tests it against Auger; `08_viable_bounds.py` builds `results_followup/viable_bounds_summary.csv` and `figures/uhecr_lattice_crpropa_viable.png`.

### crpropa/ mixed-composition fit (6 Dec 2026)

`09_mixed_export.py` (on the CRPropa output; about 18 min for 225 models, 90 min for the 650-model fine grid) writes per-species arrival spectra, lnA moments and photon fluxes on a source grid and the grain-size grid; `10_mixed_fit.py` fits them (subprocess workers; about 30 min per configuration on the fine grid with 14 workers); `11_predict.py` writes best-fit predictions. Results in `crpropa/results_mixed/`, report `crpropa/mixed_fit_report.md`. The 506 MB fine-grid export is not included.

### crpropa/ pseudo-data calibration and GPU fitter (7 Dec 2026)

`12_toys.py` builds the model-set table (`prep`, from the CRPropa exports) and runs CPU pseudo-data fits; `14_gpu_fit.py`
runs the same fits batched on a GPU (PyTorch, float64; `bench-real` and `bench-toys` compare with the CPU fitter);
`13_toys_analyse.py` computes expected crossings and the threshold calibration. Results and instructions in
`crpropa/results_toys/README.md`. The 109 MB complete-set table used for the convergence check is not included
(rebuild with `12_toys.py prep --dmax 1e9`).

**13 Dec 2026 (review round 3):** lattice orientation and preferred frame (`crpropa/review3_response.md`, `crpropa/results_aniso/`). With a direction-dependent dispersion the EPOS-LHC mixed-fit bound is log10(a/l_P) < -0.26 in the straight-line limit (any deflection) and < -0.37 for fully scrambled directions.
