# Response to review points 2.1–2.5 (13 Dec 2026)

All bounds below are crossings of Δ(−2 ln L) = 3.84 in log₁₀(a/l_P), from the EPOS-LHC mixed-composition fit with the main emission model (Sachs elastic + inelastic N→Xγ + pion cascade). They are real-data refits over the full set of 57,750 source-model × energy-scale × grain-size combinations, run on the GPU (`14_gpu_fit.py bench-real`). For the main model the GPU profile reproduces the CPU profile to 2×10⁻⁴ in Δ. Per-variant results: `results_aniso/round3_variant_crossings.csv`. Figure: `paper/paper_fig6_robustness.png`.

## 2.1 Anisotropy of the nearest-neighbour lattice

**What we did.**
- The cubic-lattice expansion is E² = p² − (a²p⁴/12)·F(n̂), with F = n_x⁴ + n_y⁴ + n_z⁴. This was checked symbolically. F is 1 along an axis, 1/3 along a body diagonal and 3/5 on average.
- In every process the partons and all products are collinear to within m/E ≲ 10⁻¹⁰ rad, so they share F. The physics depends on a only through ξ ∝ a². Each direction is therefore exactly an axial lattice with spacing a√F, i.e. a shift of log₁₀a by s = ½log₁₀F ∈ [−0.239, 0].
- Example: N→Nγ opens at 10^19.0376 eV along an axis and at 10^19.1569 eV along a diagonal.

**Two limits.**
- *Fully scrambled directions.* The particle has passed near an axis and cooled to the axial threshold. This is the previous analysis.
- *Straight line.* Each direction keeps its own threshold. The all-sky observables are the flux-weighted mixture over the sky distribution of s. This mixture is exact because every exported array is linear in flux. It is implemented in `19_export_sky.py`, whose all-axial column reproduces the standard export bit-for-bit.

**Sky distribution of s.**
- Isotropic sky: mean s = −0.120.
- Auger exposure (Sommers 2001; latitude −35.2°, θ_max 60° or 80°), over 3000 random lattice orientations: mean s from −0.122 to −0.117.

**Results.**

| case | crossing |
|---|---|
| fully scrambled (axial) | −0.373 |
| random-walk deflection, r.m.s. 60° | −0.369 |
| 30° | −0.283 |
| 20° | −0.277 |
| 10° | −0.268 |
| 5° | −0.263 |
| straight line, isotropic sky | **−0.258** |
| straight line, Auger exposure, extreme orientations | −0.257 / −0.259 |

**Deflection regime.**
- At the bound the cutoff rigidity is E/Z ≈ 3×10¹⁹ V (He and N in the best fit).
- Extragalactic field: with B⊥ = 1 nG, 1 Mpc coherence length and 50 Mpc path, the small-angle scaling quoted by AL-Zetoun et al. (MNRAS 545, staf2203, 2026) gives about 6°.
- Coherent Galactic field: typical deflections exceed 20° at 2×10¹⁹ V, except in part of the high-latitude sky (Korochkin, Semikoz & Tinyakov, arXiv:2501.16158).
- Real particles therefore sit between the 5° and 30° cases, not at the scrambled limit.

**Change to the paper.**
- The headline bound is now **a ≲ 10^−0.26 l_P**, the straight-line limit, which holds for any deflection and any orientation.
- **10^−0.37 l_P** is quoted as the bound for fully scrambled directions.
- New subsection 2.2 ("Assumptions, lattice orientation and preferred frame"), new check paragraph, Fig. 6, and Fig. 1 updated.

**Limit of this answer.**
- Deflections are bracketed by random-walk paths, not simulated in field models.
- The pseudo-data threshold calibration was done for the axial case and has not been repeated for the sky-mixed predictions.

## 2.2 Preferred frame

- **Frame choice.** The lattice rest frame is identified with the CMB frame. That is also the frame of the propagation code, in which the background photons are isotropic.
- **Correction to observed energies.** Planck 2018 gives β = 1.23357×10⁻³ for the Sun relative to the CMB. Observed energies differ from CMB-frame energies by γ(1 + β cos ϑ). The maximum is |Δlog₁₀E| = 5.4×10⁻⁴ in any direction, or 5.8×10⁻⁴ including Earth's orbital motion. The exposure-weighted mean is −3×10⁻⁵.
- **Effect on the bound.** Since E_th ∝ a^−1/2, the change in log₁₀a is at most 1.2×10⁻³.
- **A moving lattice frame.** If the lattice frame moved relative to the CMB with speed β_L, the bound would shift by 0.05 dex in the worst direction only for β_L ≈ 0.06. The sky average shifts by 10⁻³ at that speed.
- **In the paper:** a paragraph in the new Sec. 2.2.

## 2.3 Universal coefficient

The new Sec. 2.2 opens with three separate levels of assumption:
1. The lattice gives each free field the stated dispersion.
2. The same coefficient is assigned to all elementary fields.
3. Composite coefficients follow from parton distributions.

Only level 1 follows from the discretisation. The abstract now states that the result is conditional on levels 2 and 3. The limitations list has a new item on this.

## 2.4 Hadronic final state of inelastic emission

**Bracketing variants added.** These cover the kinematic extremes rather than a single tuned model. Energy is conserved exactly in each (closure to machine precision in the cooling tables).

| variant | crossing |
|---|---|
| main (flat z above W = 2 GeV, single effective pion) | −0.373 |
| leading nucleon at maximum fraction | −0.373 |
| leading nucleon at minimum (z = 0 above W = 2 GeV: all energy to pions) | −0.372 |
| π⁰ share 0 (both channels) | −0.373 |
| π⁰ share 1 (both channels) | −0.373 |
| pion energy shared by 3 pions (softer photons) | −0.373 |
| pion energy shared by 6 pions | −0.373 |
| inelastic rate ×2 / ×0.5 (earlier) | −0.373 / −0.373 |

**Why the bound does not move.**
- These variants change the deviances of many individual source models, some by large amounts.
- The best-fitting source models at log a = −0.5 … −0.2 are the same model in every variant.
- For the π⁰ and pion-split variants their deviance is unchanged to 10⁻³, so the bound does not move.
- A flat leading-baryon spectrum is what ZEUS measured for leading protons below the diffractive peak (arXiv:0812.2416), although at W = 45–225 GeV.

**Limit of this answer.** No exclusive final-state generator was used. The variants bound, but do not model, the exclusive final state.

## 2.5 Pair-production cross section

**Text.** The paper now separates the two results:
- The threshold follows from the dispersion relation and energy conservation alone.
- The Breit–Wheeler-at-(s − Δ) cross section is a prescription. It keeps the Lorentz-invariant matrix element, has the correct threshold and LI limit, and is expected to be adequate for |Δ| ≪ s. A derivation would need the modified propagators and polarisation sums, which was not done.

**Tests.**

| case | crossing |
|---|---|
| main | −0.373 |
| predicted photon flux ×0.1 | −0.295 |
| photon limits removed | −0.295 |
| predicted photon flux ×10 | −0.529 |
| straight line + photon limits removed | −0.188 |
| 20° deflection + photon limits removed | −0.239 |

**Finding.** The photon limits are nearly active at the bound: Δ at −0.3 drops from 6.63 to 3.61 without them. The pair-production prescription therefore matters at the 0.08–0.16 dex level, and the paper says so in the abstract, Sec. 6.3 and the limitations.

**Not done.** A variant with standard (unmodified) pair production cannot be built from the stored propagation matrices, because the LI photon kernel was never computed. It would need new CRPropa runs.
