# Decision memo: is the surviving information-noise variant worth pursuing? (7 Nov 2026)

Numbers from `05_information_noise/decision_space.py`, `heating_cutoff.py` and `nonint_checks.py` (outputs saved next to
the scripts). Figure: `figures/information_noise_decision_space.png`.

## What survives

Two corners of the information-noise idea are not yet excluded. Both use atom count, or another fixed operator, as the
information measure.

1. **Whole-body reading.** Only the centre of mass of an isolated bound object is kicked, at a rate Λ × (atoms in the
   object). Bulk matter is one body, so it does not heat.
   - Today's ceiling: Λ ≲ 2.7×10⁻³ s⁻¹ per atom for r_c well below the grating period, 7.7×10⁻³ at r_c = 100 nm.
   - LISA Pathfinder is weaker for r_c ≳ 6–9 nm (excess factor 0.32 at 10 nm, 0.009 at 100 nm). It already excludes the
     ceiling value for r_c ≈ 1 nm (factor 32 for atom count, 79 for entropy).
2. **Local reading with a frequency cutoff.** Each atom is kicked, but the noise fades above f_c, so heat budgets do
   not apply. (For a correlated, CSL-like field this escape is already in Adler & Vinante, PRA 97, 052119 (2018).)
   - The full interferometric ceiling is allowed up to f_c ≈ 33 MHz (Lorentzian) to 1.1 GHz (sharp) if the noise is a
     field correlated over r_c = 100 nm.
   - It is allowed up to f_c ≈ 17–220 GHz at r_c = 100 nm if each atom's noise is independent (the cryogenic benchmark
     is the binding one there: 122 GHz sharp, 16.6 GHz Lorentzian; the earlier "19–220 GHz" used Earth only). Over
     r_c = 1 nm–1 mm the binding limit runs from ~8 GHz (sharp) / ~0.3 GHz (Lorentzian) to ~147 / ~22 GHz
     (`heating_cutoff_rc_scan.py`).
   - Above those cutoffs, Λ must fall steeply. For correlated noise it reaches 8×10⁻⁸ s⁻¹ per atom once the cutoff
     passes ~10–100 GHz.

## What the idea would have to commit to

A testable version needs all of the following, stated in advance and ideally derived from the substrate picture rather
than chosen to fit:

| Commitment | Options | Why it matters |
|---|---|---|
| Information measure | atom count; S(H_int); log-degeneracy of H_int | Measures that depend on the quantum state (von Neumann entropy, mutual information) make the dynamics nonlinear and allow signalling |
| Who gets kicked | whole bound body vs each atom | Decides whether heat budgets apply (they exclude white per-atom noise by 3.3×10³–5.4×10⁴ for atom count; up to 7.6×10⁴ for entropy) |
| Spatial correlation | independent per atom vs a field correlated over r_c | Rate ∝ N vs ∝ N² for objects smaller than r_c; sets the allowed cutoff (GHz vs 100 GHz scale) |
| Localisation length r_c | any | Interferometer and LISA bounds scale differently with r_c; for the whole-body reading, LISA Pathfinder already excludes the interferometric-ceiling value at r_c ≲ 6–9 nm (smaller Λ stays allowed) |
| Noise spectrum | white, or a cutoff f_c with a shape | Sharp and Lorentzian cutoffs differ by 7–32× in the allowed f_c |
| Strength Λ | a number per atom per second | Without it, experiments can only lower ceilings |

## The strength question decides it

Reference rates the idea might produce if Λ were tied to gravity or cosmology. These are dimensional estimates, not
predictions of any worked-out model:

| Reference | Λ per atom (s⁻¹) |
|---|---|
| Today's interferometric ceiling (r_c = 100 nm) | 7.7×10⁻³ |
| Illustrative future interferometer (10⁵ atoms, 0.1 s, 5 % visibility resolution; hypothetical) | 5×10⁻⁶ |
| Gravity-strength, G m_a²/(ħR), sodium, R = nuclear radius | 2.6×10⁻¹³ |
| Gravity-strength, same, R = atomic radius | 4.9×10⁻¹⁸ |
| Hubble rate | 2.3×10⁻¹⁸ |

- **Gap to today's ceiling:** a gravity-strength rate sits 3×10¹⁰ to 2×10¹⁵ below it.
- **Gap to the illustrative future machine:** still 2×10⁷ to 10¹² below it.

So the variant is testable only if the substrate predicts a rate at least ten million times stronger than gravity's own
scale. Nothing in the idea as written supplies such a number. Choosing one to sit just below today's ceiling would be
fitting, not predicting.

## If a strong rate were ever predicted, these tests would decide it

- **N-scaling.** Independent noise gives Γ ∝ N; a correlated field gives Γ ∝ N² for clusters smaller than r_c. The
  sodium-cluster experiment reports clusters of more than 7,000 atoms with a mass filter centred at 170 kDa
  (Pedalino et al. 2026); if its mass spread is wide enough, mass-resolved visibility within one experiment tests the
  scaling. (The earlier "spans 5,000–10,000 atoms" is not supported by any committed output and was removed
  3 Dec 2026.)
- **Composition at fixed mass.** Gold against an organic species. Atom-count noise differs by ~14× between them at
  fixed mass (1,728 vs 127 atoms at 25 kDa; the porphyrin C₇₀₇H₂₆₀F₉₀₈N₁₆S₅₃Zn₄ is 28.2 kDa for 1,948 atoms);
  mass-proportional noise does not. Realistic reach: 4.4–16× above today's ceiling at 12 ms (corrected 3 Dec 2026
  from ~15× and 3.8–14×).
- **Cutoff.** For the local reading, the predicted f_c must be justified by the substrate (an update rate or grain size).
  Heat budgets then constrain the noise above f_c, and interferometers constrain it below.

## Recommendation

Close this branch as **untestable at any natural strength**, and record it in the write-up as such. Reopen it only if a
derivation gives Λ ≳ 10⁻⁶ s⁻¹ per atom, together with the measure, the correlation structure and r_c. At that point the
N-scaling test is the cheapest decisive experiment, because it needs no new apparatus.

The classical-render branch (section 3 of the README) remains the one version of the idea that experiments will decide
cleanly without further theoretical input.
