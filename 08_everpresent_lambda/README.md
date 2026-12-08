# 08 Everpresent Λ against DESI DR2 BAO

Pre-registration: [`../docs/preregistrations/prereg_everpresent_lambda_desi.md`](../docs/preregistrations/prereg_everpresent_lambda_desi.md)
(written and saved 4 Dec 2026 before any model was compared with DESI data). Figure:
[`../figures/everpresent_lambda_desi.png`](../figures/everpresent_lambda_desi.png).

## What was tested

- **H1, Everpresent Λ Model 1 as published** (Ahmed, Dodelson, Greene & Sorkin 2004; Das, Nasiri & Yazdi 2023 I and
  II). Λ has zero mean and fluctuates as Λ = 8πα W(V)/V, where W is a Brownian path in the past-light-cone four-volume V.
- **H2, constant mean plus the same fluctuations.** Tsilioukas (arXiv:2611.06102, unrefereed, Nov 2026) argues the
  mean of the topological charge does not vanish, so a constant Λ̄ adds to the fluctuations. He gives no fluctuation
  dynamics; pairing his mean with Model 1's fluctuations is our construction. α = 0 is ΛCDM.
- **Data and likelihood:** DESI DR2 BAO, all 13 numbers with their covariance. r_d is free, so only the expansion
  history at z = 0.3–2.3 is tested. Each random seed is one possible universe. The likelihood is averaged over the
  seeds that survive to today (Das II, Method 1).

## Gates

| Gate | Result |
|---|---|
| G1: analytic limits of the simulator | matter-only four-volume exact to 6×10⁻¹³; conformal time to 3×10⁻⁸ with radiation included (production configuration). Matter-only, the conformal-time error is 2.4×10⁻⁶ (review of 3 Dec 2026), above the pre-registered 10⁻⁶: a constant start-up quadrature offset that cancels in V and in the BAO distances, so G1 as worded is not met for τ, with no effect on the results. No G1 script is committed |
| G2: DESI's ΛCDM fit reproduced | Ω_m = 0.2971 (+0.0088/−0.0085) vs 0.2975 ± 0.0086; h r_d = 101.55 vs 101.54 ± 0.73 Mpc. Simulator at α = 0 matches analytic ΛCDM χ² to 10⁻¹⁰ |
| G3: Das et al. statistics (reported) | no survivors at α = 0.02 in 5,000 runs (Das: < 10 in 10,000). Runs with 0.6 < h < 0.8 (absolute count per 5,000 seeds) peak at α = 0.009–0.010 (18–19), with 12 at α = 0.012; Das II report the peak near 0.012, so ours sits slightly lower (`g3_and_quadratic_check.txt`) |

## Results

ΛCDM: χ²_min = 10.28 for 13 points (Ω_m = 0.297).

**H1: Model 1 is strongly disfavoured (pre-registered rule: Δ₁ ≥ 9).**
- Best α = 0.007: Δ₁ = −2 ln L̂ − χ²_ΛCDM = **26.9**. Bootstrap 16–84 %: 25.9–29.0.
- At the supernova-preferred α = 0.0085 (Das II): Δ₁ = 35.2.
- Of 100,000 seeds per α, none of the survivors at any α has χ² ≤ χ²_ΛCDM + 4. The best single seed of 2 million
  realisations has χ² = 16.6.
- Most surviving universes are matter-dominated today. The fluctuations track the matter density, as expected from
  |Λ| ~ 1/√V ~ H².
- **Monte Carlo limitation (pre-registered flag).** The effective sample size at the best α is 2.2, so the average is
  set by the rarest seeds. Two post hoc checks:
  1. The low-χ² tail of the seed distribution falls slowly (d ln F/dχ² ≈ 0.03). Extrapolating it to ΛCDM-quality fits
     gives Δ₁ ≈ 22–25; extrapolating to an implausibly good χ² of 5 gives 18–20.
  2. 900,000 new seeds at α = 0.005 and 0.007 (`run_h1_convergence.py`) give Δ₁ = 30.8 and 27.3, essentially
     unchanged. Among 1.1 million surviving universes, one has χ² within ΛCDM + 4 (13.1) and none fits as well as
     ΛCDM.
  The verdict does not depend on the Monte Carlo depth. A universe that fits DESI as well as ΛCDM is so rare in
  Model 1 (0 of 459,128 and 0 of 675,128 survivors; ≲ 5×10⁻⁶ per surviving seed at 95 %) that the rarity alone costs
  Δ₁ > 9 (−2 ln 6.5×10⁻⁶ = 24). The 10× check covers 2 of the 20 α values.
- Pre-registered secondary statistic (unconditional likelihood, crashed seeds counted as zero; computed into
  `everpresent_results.json` but not previously reported): Δ₁ = 28.4 at α = 0.007 (100k seeds; 28.9 at 1M) and
  29.7 at α = 0.005 (31.6 at 1M). Verdict unchanged.
- The tail-extrapolation numbers in post hoc check 1 have no committed script. The slope 0.03 holds for the 100k
  sample at χ² ≈ 40–120; the 1M-seed sample shows the tail steepening below χ² ≈ 40 (review: an exponential tail
  fitted on χ² = 20–40 of the 1M data gives Δ₁ = 25.7–28.2), so the 22–25 range is conservative.

**H2: no preference for fluctuations; α₉₅ ≈ 1.7×10⁻³ at the pre-registered threshold (≈ 1.3×10⁻³ one-sided 95 %).**
- λ(α) = −2 ln[L_p(α)/L_p(0)] rises monotonically: 0.8, 1.9, 4.5, 6.7, 8.4 at α = 0.0005, 0.001, 0.002, 0.003, 0.004.
- α₉₅ = 0.00174, with bootstrap 16–84 % of 0.00170–0.00179 (reproduced by `h2_threshold_check.py`; not printed by
  `analyse_everpresent.py`) and effective sample sizes of 982 and 178 at the bracketing
  grid points. A quadratic fit through the origin to the α ≤ 0.002 grid points gives 0.00177 (`g3_and_quadratic_check.txt`).
- **Threshold labelling (added 3 Dec 2026).** The pre-registered rule puts α₉₅ where λ = 3.84, the two-sided χ²₁
  95 % point. For a one-sided upper limit with the null (α = 0) on the boundary, the asymptotic 95 % threshold is 2.71
  (½χ²₀ + ½χ²₁), so λ = 3.84 corresponds to about 97.5 % one-sided. At 2.71 the same interpolation gives
  α = 1.31×10⁻³ (seed bootstrap 16–84 %: 1.28–1.33×10⁻³; quadratic cross-check 1.35×10⁻³;
  `h2_threshold_check.py` → `h2_threshold_check.txt`). Neither threshold is calibrated for this non-regular,
  seed-averaged likelihood (λ grows like α^1.27 near zero); mock DESI realisations would be needed for a frequentist
  CL. The pre-registered value 1.74×10⁻³ remains the headline.
- **Mock calibration (4 Dec 2026; pre-registered in
  [`prereg_everpresent_mock_calibration.md`](../docs/preregistrations/prereg_everpresent_mock_calibration.md);
  `mock_calibration.py` → `mock_calibration_results.json`, `mock_calibration_lambda.csv`,
  `mock_calibration_output.txt`).** 1,000 mock DESI data sets per α (a surviving universe from independent seeds
  20,001–30,000 at the data's best-fit Λ̄, plus DESI-covariance noise), each analysed exactly like the data. The
  pipeline reproduces the committed λ_data (0.77, 1.90, 4.52, 6.73, 8.43). Calibrated 95 % thresholds t₉₅(α):
  1.58, 3.82, 6.27, 6.58, 3.48 at α = 0.0005, 0.001, 0.002, 0.003, 0.004 (non-monotone: at larger α, mocks drawn from
  fluctuating universes often fit far better than ΛCDM, so λ is spread to large negative values). The asymptotic
  thresholds do not hold: at α = 0.002 the 2.71 and 3.84 values would wrongly exclude 20 % and 15 % of true
  universes; at α = 0.0005 they never would.
  **Calibrated limit: α < 2.9×10⁻³ (95 %)** (bootstrap of t₉₅: 2.7–3.1×10⁻³), looser than both asymptotic values.
  This replaces 1.74×10⁻³ as the headline; the earlier values are kept as history. The supernova-preferred
  amplitude (≥ 5.1×10⁻³) remains excluded. Limits: the truth's Λ̄ is fixed at the data best fit, not marginalised.
- The supernova-preferred amplitude (≥ 0.0051 at 2σ) is **excluded** in this variant (pre-registered criterion; λ ≈ 11.3
  there, above either threshold).
- Read through Das I's heuristic α = ½(ℓ_P/ℓ_cs)², the calibrated limit means a discreteness length ℓ_cs ≳ 13 ℓ_P
  (17 ℓ_P with the uncalibrated 1.74×10⁻³). That
  interpretation is flagged by the authors themselves as one to take "with a grain of salt".

## What this means

- The one live prediction of causal-set discreteness, as currently implemented, is disfavoured by DESI DR2 BAO alone,
  with no CMB needed. Das II already found that Model 1 struggles with the CMB.
- If the mean is nonzero (Tsilioukas), the background is ΛCDM plus small fluctuations. DESI limits the amplitude to
  ~5× below the supernova best fit (0.0085) and ~3× below its 2σ lower edge (0.0051). Within that variant, the constant part is untestable by
  background data (Tsilioukas's own point), and the fluctuations are bounded but not detected.

## Limitations

- BAO only, with r_d free; no CMB, BBN or supernovae.
- Model 1 is phenomenological; the true causal-set dynamics of Λ is unknown. Model 2 (Zwane et al.) was not tested.
- Deviations from Das et al.: V₀ = 0, Simpson rather than Romberg stepping. These affect early crash rates more than
  the late-time expansion.
- H1's seed average is Monte Carlo-limited (see above). H2's limit is well converged.
- The H2 grid is coarse in α (0.001–0.002 brackets α₉₅): ±0.0001 interpolation systematic.

## Files

`everpresent_model1.py` (simulator), `bao_likelihood.py`, `run_everpresent.py` (pre-registered runs),
`analyse_everpresent.py` → `everpresent_results.txt/.json`, `run_h1_convergence.py` → `h1_convergence_output.txt`
(post hoc; the script that summarises it is not committed), `h2_threshold_check.py` → `h2_threshold_check.txt`
(post hoc, 3 Dec 2026), `make_figure.py`, `make_figure_annotated.py`. Raw χ² arrays: `h1_chi2.npz`, `h2_chi2.npz`,
`h1_convergence_chi2.npz` (Om/hrd for crashed seeds hold run-dependent values: mask on `isfinite(chi2)`).

`make_figure.py` does **not** reproduce the committed `../figures/everpresent_lambda_desi.png` (checked 3 Dec 2026): it
plots the same points but omits all annotations and hard-codes α₉₅ and the 1M-seed points. The original plotting code
is not in the repository. `make_figure_annotated.py` redraws the annotated layout from the committed outputs into
`everpresent_lambda_desi_reconstructed.png` (not committed; a reconstruction; fonts and pixel size differ). The committed figure's
"95 % limit (λ = 3.84)" label is the pre-registered nominal value (≈ 97.5 % one-sided; see above). The Pool-based
runners (`run_everpresent.py`, `run_h1_convergence.py`) fail where `multiprocessing.Pool` cannot create pipes.
