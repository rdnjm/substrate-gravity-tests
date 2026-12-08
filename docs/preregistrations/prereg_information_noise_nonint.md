# Pre-registration: do the information-noise variants survive outside interferometers?

Written 2026-10-25 before any D1 or D3 non-interferometric number was computed. (A D2 bulk-heating estimate was
computed informally in the review, `information_noise_review.md`; it is redone here under the same rules.)

## Model (white, non-dissipative localisation noise; stated so it can be falsified)

Each unit of information carried by a body triggers position localisation events at rate Λ, with the CSL-type
Gaussian kernel. The decoherence rate for separation Δx is Γ (1 − exp(−Δx²/4r_c²)). The momentum diffusion per axis
is D_p = Γ ħ²/(2 r_c²).

- **R1, local reading.** Every constituent j carries its share I_j and is localised independently at rate Λ I_j.
  For a rigid molecule this gives Γ_CM = Λ I (linear, as in the scripts). Bulk matter is then heated at
  P = Σ_j 3 Λ I_j ħ² / (4 m_j r_c²).
- **R2, whole-body reading.** Only the centre of mass of an isolated rigid body is localised, at rate Λ I_body. This
  gives no internal heating but a force noise with one-sided PSD S_F = 2 D_p on that body.

Information measures: D1 = entropy in k_B; D2 = atom count; D3 = configurational information in bits at fixed
composition and energy.

## Interferometric ceilings (inputs fixed now)

From the corrected bounds script: Λ_int(r_c) = Λ_ceil / (1 − exp(−Δx²/4r_c²)), with Δx equal to the grating period:
- C70: 991 nm (Hackermüller 2004);
- oligoporphyrin: 266 nm (LUMI, assumed);
- Na clusters: 133 nm (Pedalino 2026).

The allowed Λ_int(r_c) is the minimum over the three experiments.

## Non-interferometric benchmarks (values fixed now)

- **B1, Earth heat budget (R1; D1, D2).** Anomalous heating must not exceed the total surface heat flow, 47 TW
  (Davies & Davies 2010), over 5.97×10²⁴ kg, i.e. 7.9×10⁻¹² W/kg. Conservative choices: all mass at m_a = 56 u (iron;
  heaviest, least heating); entropy per atom 3 k_B (a lower bound for silicates and iron above about 1000 K); one atom
  per 56 u for D2.
- **B2, cryogenic bulk heating (R1; D2 only).** About 10 pW/kg unaccounted (Adler & Vinante 2018, via
  arXiv:2508.18822). Not used for D1 or D3, because the entropy and configurational information of mK solids are
  negligible.
- **B3, Antarctic ice (R1; D3).** Pauling residual entropy of ice: k_B ln(3/2) per H₂O = 0.585 bits, configurations
  degenerate in energy, so this matches D3's definition. Anomalous heating must not exceed the geothermal supply spread
  over the ice column, q/(ρh), with q = 0.06 W/m², ρ = 917 kg/m³, h = 2000 m: 3.3×10⁻⁸ W/kg. These are standard
  order-of-magnitude values, not separately verified.
- **B4, LISA Pathfinder (R2; D1).** Differential acceleration ASD 1.74 fm s⁻²/√Hz above 2 mHz, test mass 1.928 kg
  Au–Pt (Armano et al. 2018). Predicted S_Δg = 2 S_F/m². Test-mass entropy from standard molar entropies
  (Au 47.4 J mol⁻¹ K⁻¹; taken as 5.5 k_B per atom at 293 K) and an atom count of 1.928 kg / 196 u.
  D3 is not assessed under R2 (crystalline test mass), and neither is D2 (no reading-specific new information beyond
  B1/B2).

## Decision rule

For each variant, reading and benchmark, compute the improvement factor
X(r_c) = Λ_int(r_c) / Λ_benchmark(r_c), and its minimum X_min over r_c ∈ [10⁻⁹, 10⁻³] m.
- **Excluded** if X_min ≥ 10: no interferometer improving tenfold on today's could reach the allowed region.
- **Marginal** if 1 ≤ X_min < 10.
- **Survives** if X_min < 1: the benchmark is weaker than interferometry at some r_c.

A variant survives overall only if it survives under at least one reading. All verdicts hold for white,
non-dissipative noise; coloured or dissipative variants are not tested and will be reported as untested.

## Forecast fixes (step 1), reported descriptively

- **T1.** Add the Hackermüller thermal-emission model: Eq. (1) emission rate, Eq. (2) sinc decoherence function,
  C_V = 202 k_B, d = 991 nm, L = 38 cm, v = 190 m/s, σ_abs approximated and calibrated to the paper's "three visible
  photons in 4 ms at 2500 K". Repeat the shape test with the emission amplitude free and a linear-in-T nuisance term.
- **T2.** Rerun with the oligoporphyrin as the high-N species, σ_sys ∈ {0.05, 0.10, 0.20}, plus a pressure-scan
  control for collisional decoherence.
