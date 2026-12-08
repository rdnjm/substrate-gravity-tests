# Pre-registration: deriving the information-noise commitments from classical-quantum coupling (stage 1)

Written 7 Nov 2026, before any number below was computed. Saved in `docs/preregistrations/`.

## Postulate (the only new physics assumed)

The substrate renders a **classical** Newtonian potential Φ (the open "classical render" branch). The quantity that sources
Φ is the mass density plus an information density, matching the README's `G_μν + ε C_μν[ρ] = 8πG T_μν` in the Newtonian
limit:

    ∇²Φ = 4πG [ m̂(x) + ε m_u Î(x) ],

where Î(x) is a fixed (state-independent) operator density (linearity), m_u is the atomic mass unit, and ε is
dimensionless. Two measures: Î = atom-number density (D2), and Î = S(H_int)/k_B density (D1). Matter couples to Φ through
H_int = ∫ (m̂ + ε m_u Î) Φ, so the same charge appears in passive coupling, active sourcing and the CQ trade-off.

## Route A (primary): one rendered field

Use the decoherence–diffusion trade-off of Oppenheim, Sparaciari, Šoda & Weller-Davies (Nat Commun 14, 7910, 2023),
D₀ ≥ D₁ D₂⁻¹ D₁†, with D₁ proportional to the source density. In the minimal model (trade-off saturated, no extra
decoherence), the decoherence rate of a superposed body scales as the square of its total charge,
λ ∝ (M + ε m_u I)². The information-dependent part is then fixed relative to the gravitational CQ decoherence.

The five commitments follow:
1. measure = whatever enters Î (here D1, D2);
2. who is kicked = every charge, through the field (local), not the whole body and not independent per atom;
3. correlation = the CQ decoherence kernel (Diósi–Penrose-like for the viable non-local continuous model);
4. spectrum = white (continuous CQ) or a jump process (discrete CQ);
5. strength = ε, bounded by equivalence-principle tests.

## Route B (comparison): a separate information field

Φ_I is sourced only by ε m_u Î, with its own diffusion D₂,I. Same trade-off. Check whether Λ is fixed or remains free.

## Inputs (fixed now)

- MICROSCOPE final: η(Ti,Pt) = [−1.5 ± 2.3 (stat) ± 1.5 (syst)] × 10⁻¹⁵ (Touboul et al., PRL 129, 121102 (2022),
  arXiv:2209.15487). Bound used: |η| ≤ |mean| + 2σ_tot, σ_tot = quadrature sum.
- Test masses PtRh (90/10) and TiAlV (90/6/4), taken as mass fractions (standard alloy notation; not stated in the
  abstract). Standard atomic weights. Standard molar entropies at 298 K (approximate tabulated values; mixing entropy
  neglected). Only order-of-magnitude accuracy is needed.
- Interferometer ceilings and per-atom information content: as in `05_information_noise/` (C70, oligoporphyrin, Na
  clusters).
- Mass-channel squeeze for the non-local continuous model: Janse et al. conservative window, 11 orders.

## Decision rules

- Route A gives a **derived Λ** if the commitments follow without new free functions. Report the maximum
  information-dependent decoherence allowed by MICROSCOPE, as a fraction of today's interferometric ceiling.
  - If this fraction is < 5×10⁻⁶ / 7.7×10⁻³ ≈ 6.5×10⁻⁴ (the illustrative future machine relative to today), the
    information-noise signature is **unobservable in this route**, and the leading test of the postulate is the
    equivalence principle.
  - If it is above 1, the route is excluded by interferometers.
  - In between, it is a prediction worth testing.
- Route B: report whether Λ is fixed. If it is set by a free D₂,I, Route B **does not derive Λ**. Report the factor by
  which the guaranteed (trade-off-saturating) signal falls below reach.
- Benchmark before use: the Route A/B scalings must reproduce the mass-case lower bound of Oppenheim et al. Appendix F
  (l_P² D₂ ≥ M_λ²/(R_λ λ) = 10⁻⁴⁰ for M_λ = 10⁻²⁴ kg, R_λ = 10⁻⁹ m, λ = 10 s⁻¹), and the stated ε → 0 limit must give
  zero information dependence.
