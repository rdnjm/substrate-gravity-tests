# Pre-registration: derivation stage 2, fixing Λ in Route B (separate information field)

Written 4 Dec 2026, before any stage 2 number was computed. Stage 1: `prereg_derivation_cq_route.md`,
`06_derivation/README.md`. Source equations: Oppenheim, Sparaciari, Šoda & Weller-Davies, Nat Commun 14, 7910 (2023),
arXiv:2203.01982, Appendix F, Eqs. F6 and F15–F18 (non-local continuous model, Diósi–Penrose-type kernel), read in full
from the arXiv PDF on 4 Dec 2026.

## Question

Stage 1 found that Route B "moves the free parameter from Λ to D₂,I". Stage 2 asks whether Λ can be fixed without
adding a free parameter, and, if so, whether it is observable.

## Model (unchanged from stage 1 Route B)

A second classical field Φ_I, sourced by the information charge ε m_u Î(x), with its own CQ diffusion coefficient
D₂,I and the same decoherence–diffusion trade-off as gravity. Normalisation: ∇²Φ_I = 4πG ε m_u Î. A different
coupling G_I is absorbed into ε (rescaling ε → ε√(G_I/G) and Φ_I → Φ_I√(G/G_I) leaves every observable unchanged), so
G_I = G costs no generality. Measures: D2 (Î = atom number) and D1 (Î = S/k_B), as in stage 1.

Scalings, taken from F15 and F17 with the mass density replaced by the information charge density (same kernel,
charge located like the mass):
- acceleration noise on a test body of mean atomic mass A_N u: σ²_a,I = (ε/A_N)² × [F15 mass expression with D₂ → D₂,I]
- decoherence of a superposed object with information charge Q = ε m_u I and radius R, separation ≫ R:
  λ_I ∼ Q² / (l_P² D₂,I R)                                                            (F17)
Units: D₂ in kg² s m⁻³ (as defined under Eq. F6), so l_P² D₂ is in kg² s m⁻¹ and F17 gives s⁻¹. (Eq. F18 and the
repository README write "kg s m⁻¹"; the definition under F6 gives kg² s m⁻¹. Stage 2 uses F6's definition.)

## Correction carried in from stage 1 (stated before computing)

Stage 1 bounded ε in Route B with the Route A equivalence-principle (EP) formula η = ε Δx. For a separate field,
MICROSCOPE's Earth-sourced differential acceleration is second order: η_B = ε² x_E Δx (Earth's information per u
times the test-mass difference). Stage 2 uses η_B. It also reports the stage 1 value, and recomputes stage 1's
Route B window with the corrected ε.

## Closures tested (complete list, fixed now)

- **C0, trade-off alone.** Check that λ_I × σ²_a,I does not depend on D₂,I (analytically, and numerically over
  30 orders of D₂,I). If it holds, the trade-off cannot fix Λ by itself.
- **C1, Planck normalisation (the only candidate that adds no parameter).** l_P² D₂,I = κ m_P²/c, with κ ∈ [10⁻², 10²]
  (my pick of "order unity"). Then λ_I = G Q²/(κ ħ R), the Diósi–Penrose form.
- **C2, universality.** D₂,I = D₂, the mass field's own coefficient, anywhere in its allowed window (lower end
  10⁻⁴⁰ from Oppenheim et al. F18 or 10⁻³⁵ from Janse et al.; upper end 10⁻²⁴ from Janse et al.). Gives a band
  λ_I = (Q/M)² λ_grav, not a value.
- **C3, guaranteed minimum (the stage 1 pre-registered output that was not reported).** D₂,I at its
  acceleration-noise upper bound, U_I = U_mass (A_N/ε)². Report the factor by which λ_I,min falls below today's
  ceiling and below the future-machine reach. U_mass = 10⁻²⁴ (Janse) and 10⁻⁹ (Oppenheim F16, conservative).
- **C4, maximum.** The interferometer ceiling itself. Stated for completeness; it is a bound, not a derivation.

## Inputs (fixed now)

- MICROSCOPE: |η| ≤ 7.0×10⁻¹⁵, the same as stage 1. Test masses and x values as in stage 1.
- Earth: bulk-Earth composition by mass (approximately O 29.7 %, Fe 32.0 %, Si 16.1 %, Mg 15.4 %, Ni 1.8 %, Ca 1.7 %,
  Al 1.6 %, S 0.6 %, Cr 0.5 %, Na 0.2 %; McDonough's bulk-Earth model, values from memory, order-of-magnitude
  accuracy is enough because ε depends on √x_E). D1 for Earth: 1.5 k_B per atom, deliberately below typical
  solid-state values (2–4 k_B per atom at 298 K, larger in the hot interior). A lower x_E gives a larger allowed ε and
  a larger λ_I, which is the conservative direction for an "unobservable" verdict.
- Interferometer objects and today's whole-object ceilings (r_c ≪ d): from `05_information_noise/`, Γ_ceil =
  −ln(1−δ)/τ (C70, oligoporphyrin, Na cluster). Object radius R from mass and an assumed density (C70 1.7, porphyrin
  1.5, Na 0.97 g cm⁻³), my pick; λ_I ∝ 1/R, so this is an O(1) factor.
- Torsion-test atomic masses A_N = 28–195 u, the same as stage 1.

## Benchmarks (must pass before any verdict)

- B1: with charge = mass (Q = M, q_N/m_N = 1), the stage 2 functions themselves (not a separate formula) reproduce
  F18's lower bound l_P² D₂ ≥ 10⁻⁴⁰ for M = 10⁻²⁴ kg, R = 10⁻⁹ m, λ = 10 s⁻¹.
- B2: C1 with Q = M equals G M²/(ħ R) to relative precision 10⁻¹².
- B3: ε → 0 gives λ_I = 0 and η_B = 0.
- B4: the C0 product is constant to 10⁻¹² relative over D₂,I = 10⁻⁴⁵…10⁻¹⁵.

## Decision rules

- **Λ fixed?** "Derived" if C1 passes its validity check: the Planck value of D₂,I lies inside the allowed window for
  D₂,I [lower bound from today's ceilings, U_I], for every object and both measures. Otherwise "not derived".
  C2 yields a band; it counts as "derived" only if the band spans less than 2 orders.
- **Observable?** The same thresholds as stage 1, applied to C1 at the EP-limited ε and κ = 10⁻² (most favourable):
  fraction of today's ceiling ≥ 6.5×10⁻⁴ means "prediction worth testing" (also reported against the like-for-like
  1.9×10⁻³); > 1 means "excluded"; otherwise "unobservable".
- Report for each closure: λ_I per object and measure, the fraction of the ceiling, and the scaling with I (C1 gives
  λ_I ∝ I²/R, not the linear Γ = Λ I assumed in `05_information_noise/`; report this, whatever the numbers).

## Limits stated in advance

Order-of-magnitude scalings as in Appendix F ("ignoring constant factors"). One kernel (non-local continuous). The
discrete model is not treated. No full CQ simulation. κ's range is a convention for "order unity".

---

## Amendment A1 (4 Dec 2026, after the first stage 2 run; written after review)

The text above is unchanged (sha256 f7d377f325c40adbc27573324bf7f4fdd560804f799c007ecf59db61c24c0cb6). This amendment
was written **after** the first run (`derivation_stage2_routeB_output.txt`, first version), so every result of that run
was known when it was written. It changes labels, adds checks and fixes units; it does not change any threshold.

**A1.0 Disclosure of prior estimates.** The sentence "written before any stage 2 number was computed" is too strong.
Before the pre-registration was saved, order-of-magnitude estimates existed: ε_B ≈ 3×10⁻⁶ (stated in working notes before
saving) and C1 ≈ 10⁻²⁴–10⁻²⁵ of the ceiling (in earlier working; a reviewer's estimate of about 10⁻²⁴ of the
ceiling for C1 was also seen). The decision rules were not changed in response to either. Correct wording: written
before any stage 2 code was run.

**A1.1 Label for C1.** Planck normalisation adds no free parameter, but it is a naturalness assumption, not a
derivation. A C1 that passes its validity check is reported as **"Λ fixed by Planck naturalness"**, not "Λ derived".
The first run's "derived" wording is withdrawn.

**A1.2 New benchmark B5 (the same convention applied to gravity).** C1 with Q = M: l_P² D₂ = κ m_P²/c for the mass
field, compared with the mass window. Primary comparison: κ = 1 against Janse et al.'s conservative upper bound 10⁻²⁴
(direct acceleration measurements on Earth only). Also reported: Oppenheim et al.'s F16 upper bound (10⁻⁹ as quoted),
and Janse et al.'s contested relative-measurement points (atom interferometry, about one order above their 10⁻³⁵ lower
bound, as they state). Rule: B5 passes if κ m_P²/c lies inside the primary window at κ = 1. If it fails, C1 is reported
as **"a convention that already fails for gravity"**, together with the largest κ that survives. Disclosure: the
inputs (m_P²/c = 1.58×10⁻²⁴ against 10⁻²⁴) were printed as a side result of the first run, so the B5 outcome was
known before this rule was written.

**A1.3 Units, fixed before any comparison.** D₂ is defined in kg² s m⁻³ (Oppenheim et al., text under Eq. F6), so
l_P² D₂ is in kg² s m⁻¹. Each window edge is an SI evaluation of an expression with that dimension: the lower bound
M²/(R λ) (F18: M = 10⁻²⁴ kg, R = 10⁻⁹ m, λ = 10 s⁻¹ gives 10⁻⁴⁰), and the upper bound σ²_a N ΔT r_N³ / G² (Oppenheim
F16, identical to Janse et al. Eq. 2; their 10⁻²⁴, Eq. 5). The "kg s m⁻¹" labels in F18 and in the repository README
are typographic; Janse et al. give no units. The Planck value is fixed by dimensional analysis: ħ, G and c combine
into kg² s m⁻¹ only as ħ/G = m_P²/c = 1.58×10⁻²⁴. All comparisons in C1–C3 and B5 use kg² s m⁻¹. Residual risk:
if Janse et al. evaluated Eq. 2 in other units, B5 changes. Their Eq. 2 and their use of S_a in SI make this
unlikely, but it is not checked against their table.

**A1.4 C2 expected outcome, stated now.** The mass window spans 11 orders (Janse) or 16 (F18 lower end), so C2
cannot meet the "< 2 orders" rule. Expected and reported outcome: **band, not fixed**.

**A1.5 Headline.** The headline result is C3, the guaranteed minimum: the output stage 1 pre-registered and never
reported. C1 follows, under its A1.1 label and with B5. C4 is listed only for completeness.

**A1.6 Other equivalence-principle tests.** With ε ≈ 3×10⁻⁶, check whether other tests bound the Route B ε more
tightly than MICROSCOPE, using η_B = ε² x_source Δx:
- Eöt-Wash rotating torsion balance (Wagner et al., CQG 29, 184002 (2012), Table 3; 1σ): Be–Ti η⊕ = (0.3 ± 1.8)×10⁻¹³,
  η⊙ = (−3.1 ± 4.7)×10⁻¹³; Be–Al η⊕ = (−0.7 ± 1.3)×10⁻¹³, η⊙ = (−5.2 ± 4.0)×10⁻¹³. Sources: Earth and Sun.
- Lunar laser ranging (Williams, Turyshev & Boggs, CQG 29, 184004 (2012)): (m_G/m_I)_E − (m_G/m_I)_M =
  (−0.8 ± 1.3)×10⁻¹³, source the Sun.
- Bound used: |mean| + 2σ, as for MICROSCOPE. Sun: X = 0.73, Y = 0.25, Z = 0.02 (Z as A = 16), counting nuclei for D2;
  D1 at 1.5 k_B per nucleus (deliberately low). Moon: bulk silicate, mass fractions O 0.43, Si 0.20, Mg 0.19, Fe 0.10,
  Ca 0.03, Al 0.03 (approximate); D1 at 1.5 k_B per atom for both Earth and Moon. Test bodies: Be, Ti, Al at
  standard atomic weights; D1 from standard molar entropies (Be 9.50, Ti 30.72, Al 28.30 J mol⁻¹ K⁻¹).
- Rule: the verdict uses the smallest ε over all tests. If a test other than MICROSCOPE is tighter, rerun C1–C3 with
  it.

**A1.7 Scaling statement.** If C1 holds, the derived scaling (λ_I ∝ I²/R) does not match the Γ = Λ·I model of
`05_information_noise/`. The README is to say so in that section, whatever the numbers.

## Note A2 (4 Dec 2026, after recomputing Janse et al.'s Table I; no rule changed)

`03_classical_gravity/janse_window_check.py` recomputes Janse et al.'s Eq. 2 from their Table I. A1.3's units are
confirmed (FOM in m² s⁻³, so the bound is in kg² s m⁻¹). Two A1 statements are corrected: the contested
atom-interferometer point is 5×10⁻³⁶ (r_N = 1 fm) to 8×10⁻³⁴ (physical r_N), not "~10⁻³⁴"; and the quoted 10⁻²⁴
corresponds to physical nuclear radii (2.3×10⁻²⁴ for the best direct measurement; 6.7×10⁻²⁶ at Oppenheim et al.'s
1 fm). B5 as pre-registered (κ = 1 against the quoted 10⁻²⁴) still reads FAIL; its interpretation is that the
outcome lies inside the nuclear-radius ambiguity of the bound.
