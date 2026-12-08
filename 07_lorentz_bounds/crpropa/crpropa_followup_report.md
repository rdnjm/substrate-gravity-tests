# Follow-up, 5 Dec 2026: pair-production threshold and source cutoff

> Section 4 (evening) changes the headline: see 4.3.

![Pair-production threshold and source-cutoff scan](../../figures/uhecr_lattice_crpropa_followup.png)

Two assumptions behind the photon-limited bounds of `crpropa_liv_report.md` were tested on the existing CRPropa output
(3.0 M primaries; no new propagation): the threshold shift used for photon pair production, and the injection of nucleons
above the emission threshold. Kit changes: `liv_physics.PAIR_MODE`, `em_tables.py --pair`, sharp cutoffs in `analysis.Q`,
`05_analyse.py --sources-json/--models/--escale/--no-report` and a viability flag, `cutoff_sources.json`, `run_followup.sh`.
Self-tests pass, including a new closed-form-vs-brute-force check of the exact threshold.

## 1. Pair-production threshold

For a photon of energy E on a background photon ε (head-on, collinear, E ≈ p), with e⁺ and e⁻ carrying fractions y and 1 − y
of the momentum and u = y(1 − y), energy conservation with the lattice dispersion E_X = p + m²/2p − (ξ/2) S_X p³ gives

    4Eε ≥ m_e²/u + ξE⁴ [S_γ − S_e (1 − 3u)].

The threshold is the minimum of the right-hand side over u ∈ (0, 1/4]:

- **sym** (used for the 5 Dec 2026 results): u = 1/4, Δ = ξE⁴ (S_γ − S_e/4).
- **asym** (exact): u* = min(m_e / (E² √(3ξS_e)), 1/4). Above E ≈ 10^17.39 (a/l_P)^−1/2 eV the minimum moves to an
  asymmetric split, because a subluminal electron that carries most of the momentum lowers the final-state energy. Then
  Δ = 2√(3ξS_e) m_e E² + ξE⁴ (S_γ − S_e) − 4m_e². At high energy, Δ_asym/Δ_sym → (S_γ − S_e)/(S_γ − S_e/4) = 0.090.
  (Asymmetric thresholds for LIV pair production: Jacobson, Liberati & Mattingly 2002; Gagnon & Moore Sec. V C treat
  p → pe⁺e⁻ with one electron at small x.) The closed form agrees with a brute-force minimum over y to < 10⁻³.
- **li**: Δ = 0, Lorentz-invariant attenuation. This is the most conservative bracket for photon survival.

In all three cases the cross section is Breit–Wheeler at s − Δ. Since asym is the correct kinematic threshold, **asym
supersedes sym**.

Persistent combined bounds on log10(a/l_P), all four channels. "Main" is the main source model at energy scale 1; the
range covers six source models × three energy scales.

| composition | sym (5 Dec, superseded) | asym: main (range) | li: main (range) |
|---|---|---|---|
| p 100 % | -4.0 | -3.4 (-4.0 .. -2.6) | -2.5 (-2.6 .. -2.3) |
| p 10 % | -3.2 | -2.5 (-3.0 .. -2.1) | -1.5 (-1.7 .. -1.3) |
| He 100 % | -3.9 | -3.4 (-3.8 .. -2.4) | -2.4 (-2.6 .. -2.2) |
| He 10 % | -3.2 | -2.6 (-3.0 .. -2.0) | -1.4 (-1.7 .. -1.2) |
| N 100 % | -3.9 | -3.3 (-3.9 .. -2.3) | -2.2 (-3.5 .. -1.8) |
| N 10 % | -3.2 | -2.6 (-3.0 .. -1.9) | +1.1 (+0.9 .. +1.3) |
| Si 100 % | -3.6 | -3.0 (-3.7 .. -2.1) | +0.7 (-2.2 .. +0.9) |
| Si 10 % | -2.8 | -2.2 (-2.9 .. -1.6) | +1.6 (+1.4 .. +1.8) |
| Fe 100 % | -3.2 | -2.6 (-3.4 .. -1.9) | +1.0 (+0.9 .. +1.1) |
| Fe 10 % | -2.4 | -1.8 (-2.6 .. +1.9) | +1.9 (+1.7 .. +2.2) |

- The asym bounds are 0.5–0.7 dex weaker than sym and remain photon-limited.
- With li the photon bound largely disappears. The spectrum criterion then sets the bound: pure protons 10^−2.5, the same as the
  spectrum-only value. Helium goes to 10^−2.4 (100 %) and 10^−1.4 (10 %), N 100 % to 10^−2.2, and the other cases
  (N 10 %, Si, Fe) to ≥ 10^+0.7.
- The spectrum-only bounds do not depend on the pair prescription (checked: identical in all three runs).
- The pion-only variant gives p 100 % = -3.2 (sym), -3.0 (asym),
  -1.5 (li). As before, this variant omits the lattice photopion shift and is not the
  pion-only reference.

**Dependence on S_γ − S_e.** With exact kinematics, photon transparency at high energy depends on S_γ − S_e = 0.769 − 0.716
= 0.053. These are Gagnon & Moore's Table II totals at 10^11 GeV; the paper gives no detailed error analysis of its PDF
evolution. In Table II the photon's content is 69.2 % bosonic (gauge, gluon, Higgs) and 7.7 % fermionic; the electron's
is 68.4 % fermionic and 3.2 % bosonic. If the lattice gave fermions a p³ coefficient r times the bosons' (the repo assumes
r = 1), then S_e > S_γ for r > 1.09. Vacuum photon decay γ → e⁺e⁻ would then open at high energy, and the photon-limited
bounds would no longer apply in this form. This case is not modelled.

## 2. Source cutoff

45 source models were scanned: injection ∝ E^−γ with a rigidity cutoff at E_cut = Z × 10^x eV, x = 18.5 .. 22.0 in steps of
0.25, for γ = 2.4 exponential, γ = 2.4 sharp, and γ = 1.0 exponential. Each was run with both the sym and asym tables, at
energy scale 1, all channels. Flags:

- **n/v (not viable):** the Lorentz-invariant model puts no flux in the 10^19.65 eV reference bin, so neither the normalisation
  nor the "empty reference bin" exclusion is defined.
- **LI-excl.:** the model's ordinary cosmogenic photons already exceed the Auger limit without LIV.
- **°:** the Lorentz-invariant photons are ≥ 30 % of the limit.

Bounds (asym unless stated), log10(a/l_P), by x = log10(E_cut/Z eV):

| model | 18.5 | 19.0 | 19.5 | 20.0 | 20.5 | 21.0 | 21.5 | 22.0 |
|---|---|---|---|---|---|---|---|---|
| γ 2.4 exp, p 100 % | LI-excl. | -1.4 | -1.8 | -2.2 | -2.7 | -3.1 | -3.4 | -3.7 |
| γ 2.4 exp, p 10 % | -1.1 | -1.3 | -1.5 | -1.8 | -2.1 | -2.4 | -2.5 | -2.6 |
| γ 2.4 exp, Fe 100 % | +1.3 | +1.1 | -0.8 | -1.5 | -1.9 | -2.3 | -2.6 | -2.8 |
| γ 2.4 exp, Fe 10 % | +2.4 | +2.1 | +2.0 | +1.8 | -1.4 | -1.6 | -1.8 | -1.9 |
| γ 2.4 sharp, p 100 % | n/v | n/v | n/v | -1.8 | -2.4 | -3.0 | -3.6 | -3.8 |
| γ 2.4 sharp, p 10 % | n/v | n/v | n/v | -1.5 | -2.1 | -2.5 | -2.6 | -2.7 |
| γ 2.4 sharp, Fe 100 % | +1.9 | +1.1 | +1.0 | -1.0 | -1.7 | -2.3 | -2.8 | -2.9 |
| γ 2.4 sharp, Fe 10 % | +2.4 | +2.0 | +1.9 | +1.7 | -1.4 | -1.8 | -1.9 | -1.9 |
| γ 1.0 exp, p 100 % | -1.2° | -1.5 | -2.0 | -2.6 | -3.5° | -5.9° | LI-excl. | LI-excl. |
| γ 1.0 exp, p 10 % | -1.1 | -1.3 | -1.7 | -2.2 | -2.8 | -3.5 | -4.1 | -5.0° |
| γ 1.0 exp, Fe 100 % | +1.1 | -0.5 | -1.6 | -2.4 | -3.3 | -4.5 | -5.5° | LI-excl. |
| γ 1.0 exp, Fe 10 % | +1.8 | +1.4 | -1.3 | -2.0 | -2.7 | -3.6 | -4.9 | -5.2 |
| γ 2.4 exp, p 100 %, symmetric split | LI-excl. | -1.7 | -2.2 | -2.7 | -3.2 | -3.6 | -4.0 | -4.3 |
| γ 2.4 exp, Fe 100 %, symmetric split | +1.3 | +1.1 | -1.1 | -1.9 | -2.4 | -2.9 | -3.2 | -3.4 |

Findings:

- The bound weakens steadily as the cutoff falls. For γ = 2.4 with an exponential cutoff, pure protons go from 10^−3.4
  (x = 21.5) through 10^−2.2 (x = 20) to 10^−1.4 (x = 19); the x = 18.5 pure-proton model is excluded without LIV
  (normalising its far tail to the reference bin overproduces cosmogenic photons). Pure iron goes from 10^−2.6 (x = 21.5)
  to 10^−1.5 (x = 20) and then to 10^+1.3 (x = 18.5).
- At low cutoffs the bound approaches the threshold argument. Nucleons observed in the reference bin must not themselves be
  above the N → Nγ threshold: log10(a/l_P) < 2[19.038 − (19.65 − log10 A)], i.e. −1.2 (p), 0.0 (He), +1.1 (N), +1.7 (Si),
  +2.3 (Fe). This floor needs no assumption about the sources beyond "the observed particles exist".
- Sharp cutoffs give results similar to exponential ones where viable. Pure-proton sharp-cutoff models are not viable for
  x ≤ 19.5.
- For γ = 1.0 at high cutoffs, the Lorentz-invariant photons are 25–87 % of the limit, and the model is excluded without LIV
  at x ≥ 21.25 for protons. The tight bounds there (down to 10^−5.9) therefore rest on that background and are not robust.
- Against sym, asym changes the cutoff-scan bounds by a median of +0.4 dex (range −0.2 to +0.7) over 418 viable,
  non-LI-excluded models.

## 3. What changes in the headline

The quoted lattice bound becomes the asym one: pure protons a ≲ 10^−3.4 l_P (10^−4.0 .. 10^−2.6); 10 % protons ≲ 10^−2.5;
pure iron ≲ 10^−2.6 (10^−3.4 .. 10^−1.9); 10 % iron ≲ 10^−1.8 (10^−2.6 .. 10^+1.9). It holds under these conditions:

1. Sources inject nucleons above the emission threshold. The bound follows the cutoff as in Section 2. For proton sources
   whose rigidity cutoff is 10^20 V, it is 10^−2.2.
2. S_γ > S_e, i.e. the universal-K lattice; it fails for a fermion/boson coefficient ratio above 1.09.
3. Breit–Wheeler at s − Δ above threshold.

Without the lattice change of photon absorption (li), the pure-proton bound is 10^−2.5, the spectrum-only value.

Not done: the bootstrap was not rerun for the new variants (it gave ≤ 0.02 dex before); and the lowest-cutoff models were not
checked for a fit to the Auger spectrum. All criteria compare the LIV prediction with each model's own Lorentz-invariant one.

Files: `results_followup/` (`pair_prescription_bounds.csv`, `cutoff_scan_bounds.csv`, the raw `bounds_*.csv` and
`scan_cut_*.csv.gz`), figure [`uhecr_lattice_crpropa_followup.png`](../../figures/uhecr_lattice_crpropa_followup.png) (`make_followup_figure.py`).


## 4. Revision (5 Dec 2026, evening): threshold floor as the headline; spectrum viability of the source models

### 4.1 Floor from the highest-energy events

A nucleon observed with energy E/A must be below the lowest emission threshold, N → Nγ at 10^19.0376 (a/l_P)^−1/2 eV:

    log10(a/l_P) < 2 [19.0376 − log10 E + log10 A].

Auger Table VI has 6 events (Ncorr) in the bin 10^20.1–10^20.2 eV and none above. With E = 10^20.1 eV (the lower bin edge),
taken at the −14 % energy-scale limit (log10 E = 20.043):

| A | p | He | N | Si | Fe |
|---|---|---|---|---|---|
| floor at 10^20.1 eV | −2.12 | −0.92 | +0.17 | +0.77 | +1.37 |
| floor at 10^20.1 eV, −14 % scale | −2.01 | −0.81 | +0.28 | +0.88 | +1.49 |
| (v9: at the 10^19.65 eV reference bin) | −1.22 | −0.02 | +1.07 | +1.67 | +2.27 |

Assumptions:
- the per-nucleon (superposition) picture. For coherent emission by a nucleus, S_A = S_p/A² gives the same scaling with A;
- the heaviest nucleus present at 10^20.1 eV is no heavier than iron;
- the threshold is sharp: a particle above threshold sheds energy before it reaches us. This is supported here only by an
  order-of-magnitude estimate (α m²/E ~ 10⁻³ eV, i.e. sub-millimetre decay lengths, times a near-threshold phase-space
  factor), not by a computed rate;
- the values of S_p and S_γ (Gagnon & Moore Table II).

The floor does not depend on source models, propagation, the pair-production prescription or S_γ − S_e. Composition-free
(≤ Fe) headline: **a ≲ 10^1.5 l_P**. If the six events include protons: **a ≲ 10^−2.0 l_P**.

![Viable-model bounds and floor](../../figures/uhecr_lattice_crpropa_viable.png)

### 4.2 Spectrum viability of the source models (`07_viability.py`, criteria fixed before the outcome)

- **fp = 1** (the species is all of the 10^19.65 eV bin): the Lorentz-invariant spectrum, normalised to that bin, is compared
  with Ncorr in every bin with centre ≥ 19.55. The statistic is the Poisson deviance; the p-value comes from Monte Carlo with
  renormalisation to the drawn reference count (calibration on data-like spectra: 0.5 % of trials below p = 0.003). A model
  is not viable if p < 0.003. Ranges starting at 10^19.0 and 10^18.7 are reported for sensitivity.
- **fp = 0.1:** one-sided. A model is not viable if the species alone exceeds the 95 % Poisson upper limit in any bin
  ≥ 10^18.7.
- **Cutoff-scan models** are additionally dropped if they are not flux-viable, are excluded without LIV, or have
  Lorentz-invariant photons ≥ 30 % of the limit. The six standard models are all below 0.25.

Result:
- Most single-species models do not reproduce the suppression. Above 10^19.5 eV they fall too slowly. Pure protons, main
  model, s = 1: 215 vs 152 events at 10^19.75, and 5.1 vs 0 above 10^20.2.
- **The v9 main model is not viable for p, He and Fe at 100 %** (p = 0.0002, 0.0004, 0.0001).
- From 10^19.0 or 10^18.7, almost no single-species model survives: 0–3 per species.

Persistent combined bounds (all channels, exact pair threshold) over viable models only: six standard models × three energy
scales, plus 45 cutoff models at s = 1.

| composition | viable / scanned | range over viable | best-fitting model (100 %): bound | floor (−14 %) |
|---|---|---|---|---|
| p 100 % | 15/63 | -3.7 .. -2.0 | ce2.4_20.00, s = 1, p = 0.246: -2.2 | -2.0 |
| p 10 % | 51/63 | -4.4 .. -1.2 | (one-sided test only) | — |
| He 100 % | 14/63 | -3.5 .. -1.9 | ce2.4_20.25, s = 1, p = 0.290: -2.2 | -0.8 |
| He 10 % | 47/63 | -4.7 .. -1.2 | (one-sided test only) | — |
| N 100 % | 20/63 | -3.9 .. -2.0 | main, s = 1.14, p = 0.163: -3.2 | +0.3 |
| N 10 % | 54/63 | -5.0 .. +1.2 | (one-sided test only) | — |
| Si 100 % | 38/63 | -3.7 .. +0.9 | g2.1, s = 0.877, p = 0.049: -3.7 | +0.9 |
| Si 10 % | 62/63 | -5.2 .. +1.8 | (one-sided test only) | — |
| Fe 100 % | 1/63 | +1.4 .. +1.4 | ch2.4_18.75, s = 1, p = 0.004: +1.4 | +1.5 |
| Fe 10 % | 63/63 | -5.2 .. +2.4 | (one-sided test only) | — |

Reading:
- **Pure protons:** the best-fitting model (γ = 2.4, E_cut = 10^20 V, p = 0.25) gives 10^−2.2. That is 0.2 dex beyond the
  floor; the weakest viable model gives 10^−2.0, which equals the floor.
- **Pure iron:** one model of 63 is viable (sharp cutoff at Z × 10^18.75 eV, p = 0.004, just above the cut). Its bound, 10^+1.4,
  is the floor.
- **He and N at 100 %:** the propagation bounds are tighter than the floor by 1.1–2.3 dex (weakest viable model) and
  1.4–3.5 dex (best fit), because they test the nuclei's
  emission at the source rather than only the observed energy.
- **10 % cases:** the one-sided test removes few models, so their ranges (up to 10^+2.4 for Fe) reflect the unconstrained
  rest of the flux.

Values such as 10^−3.4 (pure protons, v9) or 10^−4.0 (v8) come from models that do not reproduce the measured spectrum above
10^19.5 eV.

Caveats:
- Single-species models are a restrictive reading. The natural framework is a mixed-composition fit with the lattice term
  (as in Auger's combined fit), which was not done here.
- Ncorr are unfolded counts treated as Poisson.
- The cutoff scan has only s = 1.
- The viability cut (p ≥ 0.003) was chosen before the outcome. At p ≥ 0.05, pure iron would have no viable model and pure
  protons would keep 7: `viability.csv` holds all p-values.

### 4.3 What the repo quotes now

1. **Floor (headline):** a ≲ 10^1.5 l_P for any composition up to iron; a ≲ 10^−2.0 l_P if the highest-energy events include
   protons.
2. **Full propagation, spectrum-viable single-species sources:** pure protons 10^−2.2 for the best-fitting model (10^−3.7 ..
   10^−2.0 over viable models); pure iron no stronger than the floor; He 100 % 10^−2.2, N 100 % 10^−3.2 (best fits). These
   assume injection above threshold, S_γ > S_e and Breit–Wheeler at s − Δ (Sections 1–2).
