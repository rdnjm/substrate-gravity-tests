# Pre-registration: Everpresent Λ against DESI DR2 BAO

Written 4 Dec 2026. No Everpresent-Λ model has been compared with DESI data at the time of writing. Done so far:
- read the model papers (Das, Nasiri & Yazdi I and II; Zwane, Afshordi & Sorkin) and Tsilioukas (arXiv:2611.06102);
- downloaded the DESI DR2 data;
- written the simulator and checked it against analytic limits and Das et al.'s survival and H₀ statistics. These
  checks use the simulator only.

## Question

Is the causal-set Everpresent Λ (Model 1) consistent with the DESI DR2 BAO distances, relative to ΛCDM? A second
question: if a constant mean Λ is added (the Tsilioukas variant), how large can the fluctuation amplitude α be?

## Hypotheses

- **H1, Model 1 as published.** Zero-mean Λ, Λ_i = 8πα W_i/V_i, with W a Brownian path in the past-light-cone
  four-volume V. Parameters: α, Ω_m h² = 0.14 (Das II), and the seed. S₀ = 0; n = 10,000 equal steps in a; Λ from the
  previous step.
- **H2, constant mean plus fluctuation.** Λ_i = Λ̄ + 8πα W_i/V_i, with free Λ̄ ≥ 0. Tsilioukas argues the mean is
  nonzero but gives no fluctuation dynamics, so pairing his mean with Model 1's fluctuations is our construction.
  α = 0 is flat ΛCDM.

## Data and likelihood

- DESI DR2 BAO, all tracers, 13 numbers with the full covariance (CobayaSampler/bao_data, `desi_bao_dr2/
  desi_gaussian_bao_ALL_GCcomb_*`). These match the paper's Table IV.
- Gaussian χ². The amplitude c/(H r_d) is profiled analytically, so r_d is free and the early universe is not tested
  (BAO used as an uncalibrated ruler, as in DESI's "DESI alone" fits).
- ΛCDM reference: flat, Ω_r h² = 4.18×10⁻⁵, χ² minimised over Ω_m.

## Monte Carlo design

- Seeds: H1 uses seeds 1–100,000 at each α ∈ {0.001, 0.002, …, 0.020}. H2 uses seeds 1–10,000 at each
  α ∈ {0, 0.0005, 0.001, 0.002, 0.003, 0.004, 0.006, 0.008, 0.010, 0.012} and each Λ̄/3 ∈ {1.50, 1.55, …, 3.50} (in
  units of 8πGρ_m0/3).
- Common random numbers: the same seed gives the same ξ sequence at every α and Λ̄.
- Crashed realisations (H² ≤ 0 before a = 1) are excluded, as in Das et al. (primary). Counting them as zero
  likelihood (unconditional) is reported as secondary.
- Seed-marginalised likelihood (Das II, App. A, Method 1): L̂(θ) = mean over surviving seeds of exp(−χ²_s(θ)/2).
- Monte Carlo errors: bootstrap over seeds (200 resamples); effective sample size ESS = (Σw)²/Σw².

## Statistics and decision rules

**H1.** Δ₁ = −2 ln[max_α L̂(α)] − χ²_ΛCDM,min.
- Δ₁ ≥ 9: strongly disfavoured relative to ΛCDM.
- 4 ≤ Δ₁ < 9: disfavoured.
- −4 < Δ₁ < 4: not distinguished.
- Δ₁ ≤ −4: preferred.
- Also reported: Δ₁ at the supernova-preferred α = 0.0085 (Das II: 0.0085 ± 0.0017); the fraction of surviving seeds
  with χ² ≤ χ²_ΛCDM and with χ² ≤ χ²_ΛCDM + 4; and the best single seed (descriptive only, because it carries a
  large look-elsewhere effect).
- If ESS < 10 at the maximising α, the result is labelled Monte Carlo-limited. Δ₁ is then quoted as a range from the
  bootstrap.

**H2.** Profile L̂ over Λ̄: L_p(α). λ(α) = −2 ln[L_p(α)/L_p(0)].
- If min λ ≤ −4: DESI DR2 BAO prefer fluctuations on top of a constant Λ.
- Otherwise report the 95 % upper limit α₉₅ (λ = 3.84, interpolated on the grid).
- If α₉₅ < 0.0051 (the supernova value minus 2σ): the supernova-preferred amplitude is excluded in this variant.

## Gates (must pass before any decision is used)

- **G1.** Simulator analytic limits: matter-only V(τ) and τ(a) to ≤ 10⁻⁶ relative. Already passed: 6×10⁻¹³ and
  3×10⁻⁸.
- **G2.** The ΛCDM BAO-only fit reproduces DESI's Ω_m = 0.2975 ± 0.0086 and h r_d = 101.54 ± 0.73 Mpc to within 0.002
  and 0.3 Mpc. The H2 simulator at α = 0 must reproduce the analytic ΛCDM χ² to ≤ 0.01.
- **G3 (reported, not gating).** Survival and H₀ statistics compared with Das I and II. Already: no survivors at
  α = 0.02 in 5,000 runs (Das: < 10 in 10,000); α ≈ 0.012 gives the most runs with 0.6 < h < 0.8 (Das II).

## Known limitations (stated in advance)

- BAO only, with r_d free. CMB, BBN and supernovae are not used. Das II report that Model 1 struggles with the CMB
  unless Λ is suppressed near last scattering.
- Model 1 is a phenomenological implementation; the true causal-set dynamics of Λ is unknown.
- Deviations from Das et al.: V₀ = 0 (theirs is V₀ = 1 in unstated units); Simpson stepping instead of Romberg.
  Both affect early crash rates more than the BAO-era expansion.
- Tsilioukas (2611.06102) is an unrefereed single-author preprint. H2 tests a combination he motivates but does not
  specify.

## Erratum (added 4 Dec 2026, after the runs; decision rules unchanged)
G3 above says α ≈ 0.012 gives the most runs with 0.6 < h < 0.8. The data printed at the time did not show that. Counted
in absolute numbers per 5,000 seeds, the peak is at α = 0.009–0.010 (18–19 runs), with 12 at α = 0.012
(`08_everpresent_lambda/g3_and_quadratic_check.txt`). G3 was a reported comparison, not a gate.

## Review notes (review of 3 Dec 2026; decision rules unchanged, nothing above edited)
- "These match the paper's Table IV" holds for the 13 mean values. The covariance is DESI's released likelihood
  covariance (Cobaya bao_data), whose errors and correlations differ slightly from Table IV (e.g. LRG3+ELG1
  σ(D_M) 0.162 vs 0.152, r = −0.347 vs −0.416). Using the released file is the intended choice.
- The H2 rule's λ = 3.84 is the two-sided χ²₁ 95 % point. For a one-sided limit with the null on the boundary it
  corresponds to about 97.5 %; the one-sided 95 % threshold is 2.71 (α = 1.31×10⁻³). The rule was applied as
  written; the README now quotes both (`08_everpresent_lambda/h2_threshold_check.py`).
- G1 as worded (matter-only τ(a) to ≤ 10⁻⁶) is not met for τ: 2.4×10⁻⁶ (a constant start-up offset that cancels in
  V and the BAO distances). The quoted 3×10⁻⁸ is with radiation included.
- The pre-registered secondary (unconditional likelihood) was computed but not reported until 3 Dec 2026 (README).
- The dates written in this file postdate the review date (3 Dec 2026); the author should confirm them (CHANGES.md).
