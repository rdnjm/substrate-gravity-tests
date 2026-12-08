# Derivation programme: information-sourced classical gravity (stage 1, 7 Nov; stage 2, 4 Dec 2026)

Pre-registration: [`docs/preregistrations/prereg_derivation_cq_route.md`](../docs/preregistrations/prereg_derivation_cq_route.md)
(written before any number was computed). Code: `derivation_cq_route.py`; output: `derivation_cq_route_output.txt`.

## Why this route

The information-noise branch needed five commitments: an information measure, who gets kicked, the spatial
correlation, the noise spectrum, and a strength Λ. Choosing them one at a time would be fitting. This route makes one
assumption and lets the five follow from it. The assumption ties the idea to the open "classical render" branch and to
the README's own correction term, `G_μν + ε C_μν[ρ] = 8πG T_μν`.

## Postulate

The substrate renders a **classical** Newtonian potential Φ, sourced by mass plus an information density:

    ∇²Φ = 4πG [ m̂(x) + ε m_u Î(x) ],      H_int = ∫ (m̂ + ε m_u Î) Φ d³x.

- Î(x) is a fixed operator density, which keeps the dynamics linear: atom number (D2) or S(H_int)/k_B (D1).
- ε is dimensionless; m_u is the atomic mass unit.
- The "gravitational charge" c = m + ε m_u I appears in three places: passive coupling, active sourcing, and the
  decoherence–diffusion trade-off of classical-quantum (CQ) dynamics, D₀ ≥ D₁ D₂⁻¹ D₁† (Oppenheim, Sparaciari, Šoda &
  Weller-Davies, Nat Commun 14, 7910 (2023), Eq. 29), where D₁ is proportional to the source density.

## Derivation (Route A: one rendered field)

1. **Equivalence principle.** A body with mass M and information I has gravitational-to-inertial ratio 1 + ε x, where
   x = I/M in units of 1/u. Two test masses differ in acceleration by η(A,B) = ε (x_A − x_B).
2. **Decoherence.** In the minimal CQ model (trade-off saturated, no added decoherence), the Lindblad operators are the
   source density. For a body superposed over distances beyond the kernel range, λ is proportional to the
   self-energy of its charge distribution: λ ∝ C², with C = M(1 + ε x) when the information is spread like the mass.
   Hence

       λ(ε) = λ_grav (1 + ε x)²,   information-dependent part = λ_grav (2ε x + ε² x²).

   λ_grav, the decoherence classical gravity itself causes, must lie below every interferometric ceiling. So the
   information-dependent decoherence is at most (2ε x + ε² x²) times today's ceiling.
3. **Unit check.** ε m_u I/M = ε x is dimensionless (x in 1/u, ε m_u in u), and so are η and the fraction in step 2.
   Limit ε → 0 gives no information dependence.

The five commitments in this route:

| Commitment | Fixed by the postulate as |
|---|---|
| Information measure | whatever enters Î; tested here for atom count (D2) and S(H_int)/k_B (D1) |
| Who gets kicked | every charge, through the shared classical field (local). Neither "whole body only" nor "independent per atom" arises |
| Spatial correlation | the CQ decoherence kernel: Diósi–Penrose-like 1/|x−y| for the viable non-local continuous model, δ-like for discrete models |
| Noise spectrum | white (continuous CQ) or a jump process (discrete CQ) |
| Strength | ε relative to gravity's own CQ decoherence, bounded by EP tests |

## Numbers

MICROSCOPE final: η(Ti,Pt) = [−1.5 ± 2.3 (stat) ± 1.5 (syst)]×10⁻¹⁵ (Touboul et al., PRL 129, 121102 (2022),
arXiv:2209.15487). Bound used: |η| ≤ 7.0×10⁻¹⁵ (|mean| + 2σ). Test masses: PtRh (90/10) and TiAlV (90/6/4), taken
as mass fractions.

| Measure | x(TiAlV) | x(PtRh) | Bound on ε | Information-dependent decoherence, fraction of today's ceiling (C70 / porphyrin / Na) |
|---|---|---|---|---|
| D2 atom count | 0.0218 /u | 0.0056 /u | 4.3×10⁻¹³ | 7.2×10⁻¹⁴ / 6.0×10⁻¹⁴ / 3.7×10⁻¹⁴ |
| D1 entropy (298 K) | 0.080 k_B/u | 0.027 k_B/u | 1.3×10⁻¹³ | 5.5×10⁻¹⁴ / 3.8×10⁻¹⁴ / 2.6×10⁻¹⁴ |

(Porphyrin column updated 3 Dec 2026: its mass input was corrected from 25,000 u to 28,189 u, C₇₀₇H₂₆₀F₉₀₈N₁₆S₅₃Zn₄;
was 6.7×10⁻¹⁴ / 4.3×10⁻¹⁴.)

The pre-registered threshold for "observable with an illustrative future interferometer" is 6.5×10⁻⁴ of today's
ceiling. Route A falls 10 orders of magnitude short, for every object and both measures. **Verdict (pre-registered
rule): unobservable.** (The threshold mixes conventions: the 5×10⁻⁶ future reach is an r_c ≪ d value, while 7.7×10⁻³
is today's ceiling at r_c = 100 nm; like-for-like the ratio is 1.9×10⁻³. The verdict is unchanged.)

Physical scale: ε ≤ 4.3×10⁻¹³ means the information term adds at most 4.3×10⁻¹³ u per atom to the gravitating mass,
about 0.4 meV per atom. That is below the binding and thermal energies whose gravitational effect general relativity
already includes.

**Benchmark.** The mass-case lower bound of Oppenheim et al. (Appendix F, l_P² D₂ ≥ M_λ²/(R_λ λ)) evaluates to
10⁻⁴⁰ for their inputs. Note (3 Dec 2026): `benchmarks()` evaluates this formula directly and checks it against the
paper's value; it does not pass through `route_a`/`route_b`, so it checks the inputs, not the Route A/B scalings that the
pre-registration asks to reproduce it.

## Route B: a separate information field

If Φ_I is a second classical field sourced only by ε m_u Î, with its own diffusion D₂,I, the same trade-off gives:
- acceleration noise scaled by (ε/A_N)² relative to the mass case;
- a decoherence lower bound scaled by (ε/A_λ)².
The window between the two bounds on D₂,I becomes R_I = R_mass A_N² A_λ² / ε⁴. With the EP-limited ε, R_mass = 10¹¹
(Janse et al., non-local continuous) and shared G, the window spans 66–67 orders of magnitude. Λ is set by D₂,I, which
is free inside that window. **Route B does not derive Λ.** It moves the free parameter from Λ to D₂,I. (Not reported:
the pre-registered Route-B output "the factor by which the guaranteed (trade-off-saturating) signal falls below
reach"; a deviation, noted 3 Dec 2026. The conclusion does not depend on it.)

**Correction (stage 2, 4 Dec 2026).** The window above used the Route A equivalence-principle bound (η = ε Δx). A
separate field gives an Earth-sourced signal that is second order, η = ε² x_E Δx, so in Route B ε ≤ 3.4×10⁻⁶ (D2) or
1.5×10⁻⁶ (D1), not 10⁻¹³. With that ε the window spans 38–40 orders (D2) or 39–41 (D1), not 66–67. The stage 1
conclusion (Λ not derived by the trade-off) stands; the missing "factor below reach" is now reported (stage 2, C3).
Stage 1's code and output are unchanged.

## What this stage shows, and what it assumes

- In the one route that fixes all five commitments without extra choices, information-dependent decoherence is about
  10⁻¹³ of today's ceilings. The leading test of "information sources the rendered gravity" is the equivalence
  principle, which already bounds the coupling at the 10⁻¹³ level per unit of information.
- This closes the information-noise branch **within this route**. The conclusion depends on these assumptions; each is
  a place the idea could go instead:
  1. **The information charge sources the same long-range field as mass.** A short-range (Yukawa) information field
     escapes EP tests below their range; short-range force tests would then apply. Not computed.
  2. **Minimal CQ model.** Decoherence beyond the trade-off minimum is allowed, but it would be a new free kernel
     (a collapse model), not derived.
  3. **Information spread like mass.** A different spatial profile changes C² by an O(1) shape factor, not by 10 orders.
  4. **Fixed-operator measures (D1, D2).** Configurational bits (D3) were not computed. MICROSCOPE's alloys have small
     mixing entropy, so a D3 bound would need different test materials.
  5. **Classical rendering.** If the rendered geometry is quantum, there is no decoherence trade-off. Information
     sourcing then shows up only as an EP violation, with the same bound on ε.
- Inputs flagged as approximate: alloy compositions read as mass fractions; standard molar entropies at 298 K
  (MICROSCOPE's operating temperature differs somewhat; mixing entropy neglected). These shift x by tens of percent at
  most and do not change any verdict.

## Stage 2: fixing Λ in Route B (4 Dec 2026)

Pre-registration: [`docs/preregistrations/prereg_derivation_stage2_routeB.md`](../docs/preregistrations/prereg_derivation_stage2_routeB.md):
the original text (sha256 f7d377f3…, written before any stage 2 code was run, though after order-of-magnitude estimates
existed: see its A1.0), plus amendment A1, written after the first run. A1 relabels C1, adds benchmark B5, fixes units,
and adds other equivalence-principle (EP) tests; no threshold changed. Code: `derivation_stage2_routeB.py` (imports
stage 1's inputs). Output: `derivation_stage2_routeB_output.txt` and `.csv` (with A1); the first run's output is kept as
`derivation_stage2_routeB_output_run1.txt` and `_run1.csv`. Equations: Oppenheim et al. Appendix F, F15–F18
(non-local continuous model), and Janse et al. Eqs. 2 and 5, both read in full from arXiv (2203.01982, 2403.08912).

**Units (A1.3).** D₂ is defined in kg² s m⁻³ (text under Oppenheim et al. Eq. F6), so l_P² D₂ is in kg² s m⁻¹. Every
window edge is an SI evaluation of an expression with that dimension: M²/(Rλ) for the lower edge (F18) and
σ²_a N ΔT r_N³/G² for the upper edge (F16, which is Janse et al.'s Eq. 2). The "kg s m⁻¹" in F18 and in the top-level
README is a typographic slip. The only combination of ħ, G and c with these units is ħ/G = m_P²/c = 1.58×10⁻²⁴.

**Why the trade-off alone cannot fix Λ (C0).** Noise grows as D₂ (F15) and decoherence falls as 1/D₂ (F17), so for
the information field λ_I × σ²_a,I does not depend on D₂,I (constant to 4×10⁻¹⁶ over 30 orders of D₂,I). The
trade-off fixes a product, not either factor.

**Headline: the guaranteed signal (C3).** This is stage 1's pre-registered output that was never reported. Put D₂,I
at the largest value acceleration-noise data allow, which makes decoherence as small as the trade-off permits, and
take ε at its largest EP-allowed value. The information-dependent decoherence the CQ framework *guarantees* is then
**10⁻⁶¹–10⁻⁴⁰ of today's interferometer ceilings** (all objects and both measures; the range covers the noise bound,
10⁻²⁴ or 10⁻⁹, and the torsion-test atomic mass, 28–195 u). Nothing observable is guaranteed.

**C1: Λ fixed by Planck naturalness (not derived).** Setting l_P² D₂,I = κ m_P²/c (κ = 10⁻² to 10²) adds no free
parameter, but it is a naturalness choice. It turns F17 into the Diósi–Penrose form

    λ_I = G (ε m_u I)² / (κ ħ R),       I = atom number (D2) or S/k_B (D1), R = object radius,

which grows as I²/R. It does not match the linear Γ = Λ·I model of `05_information_noise/`.

| Measure | ε (tightest EP test) | λ_I, C70 / porphyrin / Na cluster (κ = 1) | Fraction of today's ceiling, κ = 10⁻² |
|---|---|---|---|
| D2 atom count | 3.4×10⁻⁶ (MICROSCOPE) | 1.7×10⁻²⁸ / 3.8×10⁻²⁶ / 2.6×10⁻²⁵ s⁻¹ | 3.0×10⁻²⁸ / 2.6×10⁻²⁵ / 1.3×10⁻²⁴ |
| D1 entropy | 1.5×10⁻⁶ (MICROSCOPE) | 2.1×10⁻²⁸ / 3.5×10⁻²⁶ / 2.7×10⁻²⁵ s⁻¹ | 3.8×10⁻²⁸ / 2.3×10⁻²⁵ / 1.3×10⁻²⁴ |

- The Planck value lies inside the allowed range for the *information* field for every object, measure and κ
  (lower end ≤ 2×10⁻⁵⁰, upper end ≥ 7×10⁻¹¹). Best case 1.3×10⁻²⁴ of the ceiling, about 21 orders below the
  6.5×10⁻⁴ threshold: unobservable.
- **B5 (A1.2): the same convention applied to gravity's own field fails.** For the mass field m_P²/c = 1.58×10⁻²⁴
  lies 1.6× *above* Janse et al.'s conservative upper bound (10⁻²⁴, direct acceleration measurements on Earth), so
  κ = 1 is excluded and only κ ≤ 0.63 survives. It lies 10 orders above the bound if Janse et al.'s contested
  atom-interferometer point (~10⁻³⁴) is accepted, and passes only against Oppenheim et al.'s original F16 bound
  (10⁻⁹ as quoted; 2×10⁻¹¹ recomputed from their inputs). **So C1 is a convention that already fails for gravity**,
  marginally on the conservative bound (within the O(1) factors Appendix F drops), and badly if relative
  measurements count. It is a weak reason to fix the information field's coefficient, and the C1 numbers should be
  read as "what Planck naturalness would give", not as a prediction.
- **B5 against Janse et al.'s own table (added later on 4 Dec; `03_classical_gravity/janse_window_check.py`).**
  Their bound is l_P²D₂ ≤ FOM·r_N³/G² with the figure of merit FOM from their Table I, in SI, so the units are
  kg² s m⁻¹ as assumed. Its value depends on the nuclear radius r_N. For the best direct measurement (Gisler et al.
  2022) it is 6.7×10⁻²⁶ with Oppenheim et al.'s r_N = 1 fm, and 2.3×10⁻²⁴ with physical radii (1.2 fm·A^1/3 ≈ 3 fm),
  which is the value their 10⁻²⁴ matches. The Planck value is then 24× too large (1 fm) or allowed at 0.68 of the
  bound (3 fm). The pre-registered rule against the quoted 10⁻²⁴ still reads FAIL, but **at the precision of the
  bound B5 is undecided**: Planck naturalness sits at the edge for gravity, within the factor-35 nuclear-radius
  ambiguity. The contested atom-interferometer point is 5×10⁻³⁶ (1 fm) to 8×10⁻³⁴ (3 fm), not "~10⁻³⁴"; against it
  the Planck value is excluded by 10⁹–10¹¹.

**C2, universality (D₂,I = D₂).** As stated in advance (A1.4): a band, not fixed. It spans 11 orders (Janse et al.'s
lower end) or 16 (Oppenheim et al.'s), and reaches at most 2×10⁻¹⁰ of today's ceiling (Na cluster, lower end 10⁻⁴⁰).

**Other EP tests (A1.6).** For a separate field the EP signal is η = ε² x_source Δx. MICROSCOPE remains the tightest
for both measures. Next are the Sun-sourced Eöt-Wash Be–Ti result (ε ≤ 4.2×10⁻⁶ for D2, 1.25× weaker; the Sun's
hydrogen gives it 21× more atoms per u than the Earth), and lunar laser ranging (7.6×10⁻⁶). The Earth-sourced
Eöt-Wash results give about 10⁻⁵. Inputs: Wagner et al., CQG 29, 184002 (2012), Table 3; Williams, Turyshev & Boggs,
CQG 29, 184004 (2012); bound |mean| + 2σ. Solar, lunar and terrestrial compositions are approximate.

**Correction to stage 1 (Route B).** Stage 1 bounded Route B's ε with the one-field formula η = ε Δx (ε ≤ 4×10⁻¹³).
The separate-field signal is second order, so ε ≤ 3.4×10⁻⁶ (D2) or 1.5×10⁻⁶ (D1), and the window on D₂,I spans 38–40
(D2) or 39–41 (D1) orders, not 66–67. Stage 1's conclusion (the trade-off does not fix Λ) stands.

**Side results.** Each interferometer object alone bounds the mass field from below (l_P² D₂ ≥ 6×10⁻⁴¹ to 1×10⁻³⁶),
weaker than Janse et al.'s 10⁻³⁵. Eq. F16 with Oppenheim et al.'s stated inputs gives 2×10⁻¹¹, not the quoted 10⁻⁹;
only the conservative end of C3 uses it.

**What stage 2 shows.** Inside the classical-quantum framework, the information-dependent decoherence the trade-off
guarantees is at most 10⁻⁴⁰ of today's ceilings. A specific value needs an extra assumption. The parameter-free one,
Planck naturalness, gives ≤ 10⁻²⁴ of the ceilings and already fails for gravity's own field. Route A (one field)
gives ≤ 10⁻¹³. The information-noise branch can be testable only outside this framework: an un-derived collapse-type
kernel (stage 1, assumption 2), a short-range information field (assumption 1), or a different theory of the
classical-quantum coupling.

**Limits.** Order-of-magnitude scalings, as in Appendix F (constant factors dropped; κ covers ±2 orders). One kernel
(non-local continuous); the discrete model was not treated. Information charge placed like the mass; smearing it over
the atom would weaken the noise bound and lower C3 further, without changing C1. Compositions of Earth, Moon and Sun
are approximate, and their D1 charges are deliberately low (1.5 k_B per atom), which errs towards a larger ε. Janse
et al.'s units are inferred from their Eq. 2, not checked against their tabulated inputs. The Eöt-Wash and LLR values
were taken from the papers' abstracts and tables as retrieved, not from a full reading. No full CQ simulation.

## Stage 2 for the discrete (ultra-local) CQ model (4 Dec 2026)

Pre-registration: [`docs/preregistrations/prereg_derivation_stage2_discrete.md`](../docs/preregistrations/prereg_derivation_stage2_discrete.md)
(written before the code ran; sha256 831a96e5…). Code: `derivation_stage2_discrete.py`; output:
`derivation_stage2_discrete_output.txt` and `.csv`. Equations: Oppenheim et al. F13–F14 and E10. With
x = l_P³D₂/m_P (kg s), decoherence is linear in the source, λ ∼ M/x, and noise grows as x. For the information field,
the pre-registered assumption is that its jump rate follows its own source density, giving noise ∝ (ε/A_N)³ x_I and
λ_I ∼ Q/x_I.

- **C0:** λ_I × σ²_a,I is independent of x_I (constant to 4×10⁻¹⁶ over 30 orders). As in the continuous model, the
  trade-off fixes only a product.
- **C3 (headline), guaranteed signal:** at most 3.5×10⁻³⁵ of today's ceilings (range 10⁻⁵⁶–10⁻³⁵).
- **C1, Planck naturalness:** x_I = κħ/c² (the only kg s combination, 1.2×10⁻⁵¹). It would decohere every
  interferometer object 10¹⁷–10²³ times faster than observed, so it is **excluded by interferometers**; surviving
  would need ε ≲ 10⁻²⁵–10⁻²³.
- **B5:** the same convention for gravity's own field lies 26 orders below the discrete window's lower edge (10⁻²⁵),
  i.e. Planck-normalised discrete CQ gravity would decohere a 10⁻²⁴ kg mass at 8×10²⁶ s⁻¹. It fails outright.
- **C2, universality:** band, not fixed (9 orders on Janse et al.'s window, 24 on Oppenheim et al.'s). Its top
  reaches 2×10⁻⁵ of the sodium-cluster ceiling, the closest any route comes, still 30× below the 6.5×10⁻⁴ threshold.
- Side check: Janse et al.'s Eq. 1 recomputed from their Table I gives x ≤ 2×10⁻¹⁵ (1 fm) or 2×10⁻¹³ (3 fm), against
  their quoted 10⁻¹⁶; not used in a decision.

## Short-range information field (assumption 1; 4 Dec 2026)

`short_range_field.py` (no pre-registration: it maps, it does not decide). A Yukawa information field escapes EP tests
below their range. Two things stay the same for any range much longer than a nucleus and the interfering object:
the acceleration-noise bound (set by nuclear-scale self terms, F15) and the self-energy decoherence of an object
superposed over more than its radius (F17). So stage 2's scalings hold with ε no longer bounded by MICROSCOPE.
Written as a Yukawa strength relative to gravity for same-material test bodies (α = ε²/A²):

- the trade-off **guarantees** decoherence at today's sodium-cluster ceiling once α(Au–Au) ≳ 1×10⁵ (Janse et al.'s
  noise bound; 4×10¹² with Oppenheim et al.'s), and above the 6.5×10⁻⁴ threshold once α ≳ 3×10³;
- with Planck naturalness (κ = 10⁻²), the ceiling is reached at α ≳ 2×10⁸.

Force tests exclude α ≥ 1 for ranges above 38.6 µm ([Lee et al. 2020](https://doi.org/10.1103/PhysRevLett.124.101101)).
So an observable short-range information field must have a range of a few µm or less, where Casimir-regime
experiments still allow large α; whether they allow 10³–10⁸ at a given range has to be read from their exclusion
curves (not digitised here). Λ, through D₂,I, is still not derived; this maps where the branch can live.

## Possible next stages

- Short-range information field (assumption 1): mapped above, not derived. A Yukawa field still cannot fix Λ.
  Next step if wanted: overlay the α thresholds on published Casimir-regime exclusion curves (sub-10 µm).
- Active-mass tests: **not needed.** In this route the same charge m + ε m_u I enters both sourcing and response, so
  the active-to-passive ratio is exactly 1 and lunar laser ranging's m_a/m_p test (3.9×10⁻¹⁴ for Al/Fe; Singh et al.,
  PRL 131, 021401 (2023)) is blind to ε. A model with active ≠ passive would violate action–reaction. Even read as a
  direct composition test, Al/Fe at 3.9×10⁻¹⁴ gives ε ≲ 2×10⁻¹², about 5× weaker than MICROSCOPE.
  (An earlier version of this note wrongly listed this as a separate bound on the sourcing term.)
- Discrete-model version of stage 2: done (section above).
- Write-up: this result replaces the "needs a predicted rate" status. In the derived version the rate is predicted,
  and it is unobservably small.
