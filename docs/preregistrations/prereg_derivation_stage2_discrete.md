# Pre-registration: derivation stage 2, discrete (ultra-local) CQ model, Route B

Written 4 Dec 2026, before any code for this stage was run. Order-of-magnitude expectations were worked out while
writing it (Planck combination for the discrete window ≈ 10⁻⁵¹ kg s, far below the mass window; Planck-normalised
information decoherence far above interferometer ceilings). They are stated here so the rules below are read
knowing that. Companion to `prereg_derivation_stage2_routeB.md` (continuous model, with amendment A1), whose
labels and benchmark B5 carry over.

## Model

Route B: a separate classical field sourced by the information charge ε m_u Î, now with the ultra-local discrete
CQ dynamics of Oppenheim et al. (Nat Commun 14, 7910 (2023), Appendix F, Eqs. F13–F14; their Eq. C25). In the
discrete model the diffusion tracks the source density, ⟨D₂⟩ = (l_P³/m_P) D₂ m(x) for the mass field. For the
information field the source density is the information charge density q(x) = ε m_u Î(x), so
⟨D₂,I⟩ = (l_P³/m_P) D₂,I q(x). This is an assumption (the discrete jump rate follows the field's own source).

Scalings from F8/F13 and E10/F14, writing x = l_P³D₂/m_P (kg s):
- acceleration noise: σ²_a ∝ G² m_N x / (T N r_N⁴) for the mass field. For the information field, force charge q_N
  and diffusion density ∝ q give σ²_a,I = (q_N/m_N)³ × [mass expression with x → x_I], with q_N/m_N = ε/A_N.
- decoherence: λ ∼ M m_P/(l_P³ D₂) = M/x for the mass field; λ_I ∼ Q/x_I with Q = ε m_u I.

## Closures (as in the continuous case)

- C0: λ_I × σ²_a,I independent of x_I (analytic and numerical over 30 orders).
- C1, Planck naturalness: x_I = κ ħ/c² (the only combination of ħ, G, c with units kg s), κ ∈ [10⁻², 10²].
  Label if valid: "Λ fixed by Planck naturalness" (A1.1). Validity: κħ/c² inside [lower bound from today's ceilings,
  noise upper bound] for every object and measure. If below the lower bound, C1 is "excluded by interferometers".
- B5: the same convention for the mass field, x = ħ/c², against the discrete mass window. Primary: Janse et al.
  Eq. 4, 10⁻¹⁶ ≥ x ≥ 10⁻²⁵ kg s. Also against Oppenheim et al. F14 (10⁻¹ ≥ x ≥ 10⁻²⁵). Pass if inside at κ = 1.
- C2, universality x_I = x: band over the mass window (9 orders, Janse; 24, Oppenheim). Expected outcome: band, not
  fixed.
- C3, guaranteed minimum (headline): x_I at its noise upper bound U_I = U_mass (A_N/ε)³, A_N = 28–195 u,
  U_mass = 10⁻¹⁶ (Janse) or 10⁻¹ (Oppenheim F14); fraction of today's ceilings.

## Inputs

ε from the tightest EP test (as in the continuous run: MICROSCOPE, ε ≤ 3.4×10⁻⁶ for D2, 1.5×10⁻⁶ for D1). Objects,
ceilings and radii as in `derivation_stage2_routeB.py` (imported, not copied).

## Benchmarks

- B1: Q = M = 10⁻²⁴ kg, λ = 10 s⁻¹ through the stage functions gives x ≥ 10⁻²⁵ (F14).
- B3: ε → 0 gives zero.
- B4: C0 product constant to 10⁻¹² relative over x_I = 10⁻⁶⁰…10⁻³⁰.
- Side check (reported, no rule): Janse et al.'s Eq. 1 upper bound recomputed from their Table I with r_N = 1 fm and
  with physical nuclear radii.

## Decision rules

The same thresholds as the continuous case: fraction of today's ceiling ≥ 6.5×10⁻⁴ means "prediction worth testing",
> 1 means "excluded", otherwise "unobservable". For C1 the fraction is reported at κ = 10², the least decoherence
(most favourable for "not excluded").
