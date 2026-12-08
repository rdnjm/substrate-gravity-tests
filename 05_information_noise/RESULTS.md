# Information-dependent noise: corrected scripts and non-interferometric tests

Pre-registration: `../docs/preregistrations/prereg_information_noise_nonint.md` (saved before any D1/D3 non-interferometric number was computed).
Review that motivated the fixes: `information_noise_review.md`. Figure: `information_noise_summary.png`.

Scripts:
- `information_noise_bounds.py`: ceilings, emission comparison, D2 heating check.
- `thermal_emission.py`: Hackermüller Eqs. (1)–(2).
- `information_noise_forecast.py`: T1, T2.
- `nonint_checks.py`: step 2.

All run from any directory. Output locations differ (3 Dec 2026 note): `information_noise_bounds.py` and
`information_noise_forecast.py` save their PNGs to the current directory (committed copies are in `../figures/`);
`nonint_checks.py`, `heating_cutoff.py` and `heating_cutoff_rc_scan.py` write CSVs to the current directory (the scan
honours `$RESULTS_DIR`); `decision_space.py` and `make_summary_figure.py` overwrite `../figures/` directly.

## Step 1: fixes and what changed

| Fix | Result |
|---|---|
| Inputs: Fein δ = 0.10 (paper: > 90 % of expected visibility); Pedalino N = 7,390; grating period per experiment | Porphyrin ceilings tighten 3.4×; Na D2 ceiling 2.73×10⁻³ /s per atom |
| Time dilation replaced by thermal emission | Time-dilation loss for C70 is ~2×10⁻¹⁹ in 4 ms even for a 1 µm vertical separation, and zero for horizontal ones. Thermal emission (Hackermüller Eqs. 1–2, σ_abs approximated and calibrated to "three visible photons in 4 ms at 2500 K") costs 0.25–1.8 % of visibility at 1500 K and 8–27 % at 1900 K, depending on the assumed σ_abs shape. These are model outputs, not measurements. The paper states that emission is negligible below 2000 K, so the 1900 K values may be overestimates |
| T1 refit, emission amplitude free | An entropy-like noise at today's C70 ceiling (56 /s) is detected in 100 % of runs at 1 % visibility error (900–1900 K or 900–1600 K). Adding one linear-in-T drift term drops detection to 0–6 %: over this window the entropy curve is nearly linear in T. False alarms with a wrong emission spectrum: 9 % (to 1900 K), 0 % (to 1600 K) |
| T2 with the demonstrated high-N species (oligoporphyrin C₇₀₇H₂₆₀F₉₀₈N₁₆S₅₃Zn₄, 1,948 atoms at 28.2 kDa, i.e. ~1,728 atoms per 25 kDa, vs gold 127 at 25 kDa) | 3σ reach at τ = 12 ms is 4.35×, 8.24×, 16.2× today's ceiling for 5 %, 10 %, 20 % species systematics (corrected 3 Dec 2026; the first version used 1,948 atoms per 25 kDa and gave 3.8×, 7.2×, 14×). Below the ceiling only for τ = 25 ms and systematics ≲ 1.6 % (was ≲ 2 %) |
| Pressure-scan control | Rough geometric estimate of the gold/porphyrin collisional difference: 4.5 % at 9×10⁻⁹ mbar, comparable to the whole ceiling-level signal (5.1 % at 12 ms; 5.8 % before the atom-density correction). A 4-point pressure scan removes it at negligible cost (8.20× vs 8.24×; was 7.21× vs 7.24×) |
| Forecast import path | Fixed |

## Step 2: outside interferometers (pre-registered)

X_min is the factor by which today's interferometric ceiling exceeds what the benchmark allows, minimised over the
localisation length r_c from 1 nm to 1 mm. Noise model: white, non-dissipative, Gaussian kernel.

| Variant | Reading | Benchmark | X_min | Verdict |
|---|---|---|---|---|
| D1 entropy | R1 local | Earth heat flow (47 TW) | 7.6×10⁴ | excluded |
| D1 entropy | R2 whole body | LISA Pathfinder (1.74 fm s⁻²/√Hz) | 0.013 | survives |
| D2 atoms | R1 local | Earth heat flow | 5.4×10⁴ | excluded |
| D2 atoms | R1 local | cryogenic bulk heating (10 pW/kg; m_a = 200 u) | 3.3×10³ | excluded |
| D3 config. bits | R1 local | Antarctic ice (Pauling entropy) | 241 | excluded |
| D2 atoms | R2 whole body | LISA Pathfinder (post hoc, not pre-registered) | 0.005 | survives |

Pre-registered overall verdicts:
- **D1** survives, under the whole-body reading only.
- **D2 and D3** are excluded under the local reading. D2 under the whole-body reading survives (post hoc check, now
  computed in `nonint_checks.py` and flagged there as not pre-registered; it was first run as a one-off calculation).
  D3 under the whole-body reading was not assessed.

The minimum over r_c always sits at large r_c, where the interferometric ceiling weakens as r_c² and the heating falls
as 1/r_c². The verdicts therefore do not depend on choosing r_c.

## What this means

- If information-dependent noise acts on the constituents of matter (the local reading, the natural field-theory
  form), then for all three information measures the planet's heat budget, or cryogenic and ice heat budgets, already
  rule it out. They do so by factors of 240 to 76,000 below today's interferometric ceilings. No improved
  interferometer could see it.
- What survives is the whole-body reading: only the centre of mass of an isolated rigid body is localised, at a rate
  set by its total information. For that reading, matter-wave interferometers are the most sensitive probe I
  checked for r_c ≳ 10 nm. LISA Pathfinder's test masses are about 75× (D1) and 200× (D2, post hoc) less sensitive at
  r_c = 1 mm, 45× and 110× at r_c = 100 nm; below r_c ≈ 6–9 nm LISA Pathfinder is the stronger probe (at 1 nm by 79×
  for D1 and 32× for D2).
- The whole-body reading needs a rule for what counts as "a body". Without one, it is not yet a well-defined model.
- Coloured or dissipative versions of any variant can evade heating bounds. They were not tested here; the
  frequency-cutoff escape for correlated (CSL-like) noise is Adler & Vinante, PRA 97, 052119 (2018).

## Allowed heating cutoff vs r_c (added 3 Dec 2026)

`heating_cutoff.py` prints the allowed cutoff for local per-atom (D2) noise at r_c = 100 nm only. The independent
per-atom (model B) limits depend on r_c through the required suppression X(r_c). `heating_cutoff_rc_scan.py` evaluates
the same functions over the pre-registered range (`heating_cutoff_rc_scan.csv`). Binding limit = minimum over the Earth
and cryogenic benchmarks (the cryostat is the stricter one for model B; Earth for model A):

| r_c | A correlated, sharp | A correlated, Lorentzian | B independent, sharp | B independent, Lorentzian |
|---|---|---|---|---|
| 1 nm | 20.8 GHz | 55 MHz | 8.0 GHz | 0.28 GHz |
| 3 nm | 10.7 GHz | 55 MHz | 16.7 GHz | 0.84 GHz |
| 10 nm | 5.2 GHz | 55 MHz | 37 GHz | 2.8 GHz |
| 30 nm | 2.7 GHz | 55 MHz | 77 GHz | 8.4 GHz |
| 100 nm | 1.07 GHz | 33 MHz | 122 GHz | 16.6 GHz |
| 300 nm | 0.39 GHz | 14 MHz | 142 GHz | 21 GHz |
| 1 µm | 0.12 GHz | 4.4 MHz | 146 GHz | 21.9 GHz |
| 10 µm | 12 MHz | 0.44 MHz | 147 GHz | 22 GHz |
| 100 µm | 1.2 MHz | 44 kHz | 147 GHz | 22 GHz |
| 1 mm | 0.12 MHz | 4.4 kHz | 147 GHz | 22 GHz |

Across both benchmarks the model-B limits span ~8–260 GHz (sharp) and ~0.3–35 GHz (Lorentzian). Model A assumes
c_s = 5.2 km/s (f_c ∝ c_s), and for clusters smaller than r_c it implies Γ ∝ N², so the ceilings used here would have to
be redone for it. The Lorentzian model-A limit is flat at small r_c because X ∝ 1/r_c² and x ∝ r_c cancel.

## The form classical-quantum gravity gives: I²/R, not linear (added 4 Dec 2026)

Everything above assumes Γ = Λ·I, linear in the information measure, with Λ a free constant. The derivation programme
(`../06_derivation/`, stage 2, Route B) shows that a separate classical information field, with the
decoherence–diffusion trade-off of classical-quantum gravity, gives a Diósi–Penrose-type rate instead:

    λ_I = g · G (m_u I)² / (ħ R),   g = ε²/κ,

for a superposition separated by more than the object radius R. It grows as I²/R (coherent sourcing through the
field), so the linear ceilings above do not apply to that model as stated. `dp_form_ceilings.py` restates them
(output `dp_form_ceilings_output.txt`, table `dp_form_ceilings.csv`):

- Interferometers bound g ≲ 9×10¹⁴ (D2) and 2×10¹⁴ (D1), both from the sodium-cluster experiment.
- The equivalence principle (MICROSCOPE, ε ≤ 3.4×10⁻⁶ / 1.5×10⁻⁶) with κ ≥ 10⁻² gives g ≲ 1×10⁻⁹ / 2×10⁻¹⁰, about
  8×10²³ times tighter. At that strength the rate is ≤ 1.3×10⁻²⁴ of today's ceilings.
- Heavier superpositions help as M²/R. At the EP-allowed strength a BMV-class 10⁻¹⁴ kg superposition would need
  ~2×10⁹ s of coherence, a 10¹⁰ u space-interferometer particle ~10¹⁴ s. Only a milligram-scale sphere superposed
  over more than its own radius (0.2 mm) would show it within ~10 ms, far beyond any planned experiment.

The linear-model ceilings above remain the right numbers for a linear, un-derived (collapse-type) information noise.

## Limitations

- **Thermal emission:** σ_abs is an approximation, not the paper's table; two shapes bracket it. Temperature is held
  constant in flight, which is valid below about 2000 K.
- **Earth benchmark:** conservative choices (all mass iron at 56 u, 3 k_B per atom).
- **Ice benchmark:** the values (0.06 W/m², 2 km, 917 kg/m³) are standard but were not separately verified.
- **LISA benchmark:** test-mass entropy from standard molar entropies (5.5 k_B per atom).
- **Collisional estimate:** geometric cross-sections only; the porphyrin density of 1.5 g/cm³ is assumed.
- **Interferometric ceilings:** they assume each localisation event destroys coherence for the whole flight, which is
  probably optimistic by a factor of order 2.
