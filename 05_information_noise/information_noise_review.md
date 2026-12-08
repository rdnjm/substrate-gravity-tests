# Review of `05_information_noise/` (substrate-gravity-tests)

> **Historical (note added 3 Dec 2026).** This is the pre-fix review that motivated the corrections in `RESULTS.md`.
> Some numbers here differ from the current outputs and are superseded: the time-dilation loss "about 10⁻¹⁸" (current
> output 2×10⁻¹⁹), the porphyrin radius "2.2 nm" (forecast uses 1.88 nm), and the porphyrin mass "25 kDa" (the
> 1,948-atom C₇₀₇H₂₆₀F₉₀₈N₁₆S₅₃Zn₄ is 28.2 kDa).

Scripts reviewed: `information_noise_bounds.py`, `information_noise_forecast.py`. Both run (the forecast needs to be
run from its own folder or with `PYTHONPATH` set, because it imports the bounds script). All outputs were reproduced.
Additional checks were computed with the scripts' own functions.

## 1. Inputs against the cited papers

| input | script | source | verdict |
|---|---|---|---|
| C70 τ, source T | 4 ms, 900 K | Hackermüller et al., Nature 427, 711 (2004), arXiv:quant-ph/0402146: sublimation ≈ 900 K, 190 m/s, "transit time of 4 ms" | correct |
| Oligoporphyrin N, τ, δ | 1948, 7 ms, δ = 0.3 (assumed) | Fein et al., Nat. Phys. 15, 1242 (2019): up to 2,000 atoms, > 7 ms, fringes reach > 90 % of expected visibility | N, τ correct; δ = 0.3 is conservative (δ ≈ 0.1 would tighten that row by 3.4×) |
| Na cluster N, τ, δ, T | 7000, 12.3 ms, 0.22, 80 K | Pedalino et al., Nature 649, 866 (2026), arXiv:2507.21211: > 7,000 atoms, > 170 kDa, L = 0.983 m, v ≈ 160 m/s, global factor 0.78, aggregation gas 77–80 K | correct; the 0.78 factor explicitly absorbs misalignment, phase averaging, vibrations, thermal and collisional decoherence, so δ = 0.22 is a fair conservative ceiling |

Two minor points:
- 170 kDa / 23 u = 7,390 atoms, not 7,000 (a 5 % effect on D2).
- The bound Λ I τ ≤ −ln(1 − δ) treats every localisation event as fully destructive anywhere in the interferometer.
  In a Talbot–Lau device the reduction depends on where the event occurs, so the bounds are order-of-magnitude
  (probably optimistic by a factor of order 2), as the script says.

## 2. Arithmetic and statistics

All printed numbers follow from the inputs:
- The ceilings (2.9×10⁻³ /s per atom, 1.19×10⁻⁴ /s per u) carry through correctly to the forecast.
- The reach formula and the Monte Carlo detection rate (0.27 at the ceiling for 2 % statistical and 5 % systematic
  error) are consistent with each other.
- The entropy and energy-variance formulas for harmonic modes are correct.
- The Debye sampling (inverse CDF of g ∝ ω²) is correct.

## 3. Physics problems

**(a) Time-dilation decoherence is not a competitor (affects the D1 comparison and T1).**
Pikovski et al., Nat. Phys. 11, 668 (2015) give τ_dec = √2 ħc²/(ΔE g Δx), with Gaussian decay e^(−(t/τ_dec)²), and
only for a separation Δx along gravity.
- For C70, ΔE = √Var(E) = 1.0 eV (900 K) and 2.4 eV (2000 K). With Δx = 1 µm vertical, τ_dec = 8×10⁶ s and
  4×10⁶ s. The visibility loss in 4 ms is about 10⁻¹⁸.
- In the horizontal-beam Talbot–Lau experiments the separation is perpendicular to g, so the effect is zero.

"Telling D1 apart from time dilation" is therefore not a discrimination task. The temperature-dependent background T1
must reject is **thermal-emission decoherence**. What Hackermüller et al. (arXiv:quant-ph/0402146) state, checked
against the full text on 7 Nov:
- C70 shows "perfect quantum interference" below 1000 K and loses all fringe visibility as the internal temperature
  rises to about 3000 K (introduction).
- Their Fig. 3 discussion: below 2000 K the emission rate is negligible; without cooling, a molecule at 2500 K with a
  4 ms transit would emit about three visible photons.
- Measured visibility against heating-laser power (Fig. 4a caption): 47 % at 0 W, 29 % at 3 W, 7 % at 6 W, 0 % at
  10.5 W. These are indexed by laser power. The corresponding mean temperatures appear only on the figure's upper axis
  and were not read off here.

The visibility losses quoted in RESULTS.md (0.25–1.8 % at 1500 K, 8–27 % at 1900 K) are **outputs of our calibrated
model** (`thermal_emission.py`: Eqs. 1–2, σ_abs shape assumed, normalised to the three-photon statement). They are
not measurements. The 1900 K values sit uneasily with the paper's "negligible below 2000 K"; the model may
overestimate near 1900 K, and the spread comes from the assumed σ_abs shape. T1's window (900–1900 K) lies below the
onset the paper describes, and the emission rate rises much faster with T than either template in the forecast.
T1 needs a thermal-emission template (the Hackermüller/Hornberger model) in its fit, or it will mistake the onset of
emission for a signal.

**(b) Per-atom noise (D2) at today's interferometric ceiling is already excluded by bulk heating, if it is white and
non-dissipative.**
- Any noise that localises positions also heats matter. For Gaussian localisation at length r_c, the heating per atom
  is 3Λħ²/(4 m_a r_c²).
- At Λ_N = 2.9×10⁻³ /s this is 1.6×10⁻⁶ W/kg (sodium) to 8.7×10⁻⁴ W/kg (hydrogen) for r_c = 0.1 µm, and 100× less
  for r_c = 1 µm.
- Low-temperature experiments reach heating rates of 100 pW/kg (10⁻¹⁰ W/kg). Radioactivity and penetrating muons
  account for this, and the residual from unknown sources is "roughly 10⁻¹¹ W/kg" (10 pW/kg). That gives an effective
  white-noise λ ≤ 3.1×10⁻¹¹ s⁻¹ at r_c = 10⁻⁵ cm = 10⁻⁷ m (Adler & Vinante, PRA 97, 052119 (2018), arXiv:1801.06857,
  Sec. I, Eq. 3 and the following text, checked against the full text on 7 Nov). The 10 pW/kg is Adler & Vinante's
  estimate built on Pobell, *Matter and Methods at Low Temperatures* (3rd ed., Sec. 10.5.4) and Nazaretski et al.
  (J. Low Temp. Phys.). It is not a single measured value. An earlier version of this file gave 3.3×10⁻¹¹ s⁻¹ via
  arXiv:2508.18822; the primary paper says 3.1×10⁻¹¹. Using that λ value or the 10 pW/kg benchmark as cited does not
  change any computed number.
- The margin is 3–8 orders of magnitude. It does not close for larger r_c: the interferometric ceiling weakens as
  (r_c/Δx)² while the heating falls as 1/r_c², so the heating at the ceiling stays at least the r_c ≈ Δx value.
- Caveat: dissipative or coloured-noise variants can evade bulk-heating bounds, as the collapse-model literature
  notes. A D2 model worth testing interferometrically has to be one of those, and should say so.
- D1 (entropy-coupled) and D3 (configurational bits) are not excluded this way, because cold crystals have almost no
  entropy or configurational information. High-entropy bulk matter (room-temperature or planetary heat budgets) could
  constrain D1; this was not computed.

**(c) T2 (gold vs hydrocarbon at equal mass) is not decisive as forecast.**
- *Systematics.* Merely reaching today's ceiling at τ = 12 ms needs a species-dependent systematic ≤ 3.8 %. The
  experiment that sets the ceiling currently needs a 22 % unexplained global factor. With 22 % the reach is 5.2× the
  ceiling (the forecast assumes 2–5 %).
- *Species.* A neutral 25 kDa (CH₂)ₙ chain is not a demonstrated beam molecule; Fein et al. used specially
  synthesised, functionalised oligoporphyrins (the script itself models them as fluorinated) to get a stable beam. With the oligoporphyrin (N/m = 0.078, about 1,950 atoms at 25 kDa) as
  the high-N species, the atom-count contrast with gold is about 15×, not 40×. The reach becomes 3.6× the ceiling
  (5 % systematic).
- *Confounds that scale like N.* At equal mass the low-density species is much larger:
  - Geometric radius about 2.2 nm against 0.8 nm for gold (my estimate from bulk densities), so roughly 7× the
    geometric collision cross-section.
  - At 9×10⁻⁹ mbar this gives an order-of-magnitude differential collisional loss of a few percent over 12 ms (my
    rough geometric estimate; van der Waals cross-sections are larger). That is the same size as the 3σ target.
    Varying the pressure separates it, since collisional decoherence scales with pressure and a substrate noise would
    not.
  - Thermal emission spectra, polarisability (grating phase) and UV absorption or ionisation in the optical gratings
    are all species-dependent. Each enters the "predicted visibility" that the readout divides out.
- *Gravity-related collapse is not species-blind.* Diósi–Penrose-type decoherence depends on the mass distribution, not
  just the mass. At equal mass it acts more strongly on the denser gold cluster: the opposite sign to D2, which helps
  tell them apart. The statement that mass-proportional noise "hits both equally" holds for CSL (r_c = 100 nm ≫ object
  size), not for DP. At 25 kDa the DP magnitude is negligible.
- *Label.* The "mass-proportional" ceiling (per u, linear) is not CSL, whose rate grows as m² for objects smaller than
  r_c. It is a separate linear toy model and should be labelled as such.

## 4. Assessment

The bounds script is a correct order-of-magnitude reading of three real experiments, and its inputs check out. The
forecast has three substantive problems:
1. Its D1 discriminator compares against an effect that is negligible here (visibility loss about 10⁻¹⁸). The real background, thermal
   emission, is missing.
2. Its headline D2 test targets a coupling that bulk-heating data already exclude by orders of magnitude, unless the
   model is dissipative or coloured.
3. Its reach depends on species-dependent systematics about 5× smaller than current practice, and on a molecule that
   is not a realistic beam species.

What survives: D1 and D3 are not obviously excluded by non-interferometric data. A heating series with a proper
thermal-emission model, or a conformer-controlled comparison (Tüxen et al., interference distinguishing constitutional
isomers, is the natural starting point), would be the cleaner tests of those definitions.

Suggested fixes:
1. Replace the time-dilation template with a thermal-emission model in T1.
2. Add a bulk-heating consistency check for D2, and state whether the model is dissipative or coloured.
3. Rerun T2 with a realistic high-N species and σ_sys ≥ 10–20 %, plus a pressure-scan control.
4. Use δ ≈ 0.1 for Fein 2019 and N = 7,390 for Pedalino.
5. Fix the import path in the forecast script.
