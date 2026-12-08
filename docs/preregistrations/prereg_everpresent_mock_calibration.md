# Pre-registration: mock calibration of the everpresent-Λ H2 upper limit

Written 4 Dec 2026, before any mock was generated. The real-data statistic is already known (README §6:
λ(α) = 0.8, 1.9, 4.5, 6.7, 8.4 at α = 0.0005, 0.001, 0.002, 0.003, 0.004; α₉₅ = 1.74×10⁻³ at the pre-registered
threshold 3.84, 1.31×10⁻³ at the asymptotic one-sided 2.71). The question is only which threshold is correct.

## Statistic (unchanged from `prereg_everpresent_lambda_desi.md`)

λ(α) = −2 ln[L_p(α) / L_p(0)], with L_p(α) = max over Λ̄ (the H2 grid, 41 values) of the seed-averaged likelihood
L(α, Λ̄) = mean over surviving seeds of exp(−χ²/2), r_d profiled analytically (`bao_likelihood.chi2_profiled`), and
L_p(0) the ΛCDM profile over the same Λ̄ grid. Template seeds 1–10,000, as in the committed run.

## Mocks

- Test values α_t ∈ {0.0005, 0.001, 0.002, 0.003, 0.004} (the committed H2 grid up to 0.004).
- For each α_t: the nuisance Λ̄* is the value maximising L(α_t, Λ̄) on the real data. A "true universe" is a
  surviving seed drawn uniformly from an **independent** seed set (20,001–30,000), simulated at (α_t, Λ̄*). Its BAO
  template, scaled by its own best-fit r_d factor against the real data, plus a Gaussian draw from the DESI DR2
  covariance, is one mock data vector.
- 1,000 mocks per α_t (fixed RNG seed 20261204).
- For each mock, compute λ(α_t) exactly as for the data, with templates from seeds 1–10,000.

## Calibration and decision

- t₉₅(α_t) = 95th percentile of λ(α_t) over its 1,000 mocks (Neyman construction for a one-sided upper limit;
  Monte Carlo uncertainty from 500 bootstrap resamples of the mocks).
- Calibrated α₉₅ = the smallest α at which the real-data λ(α) reaches t₉₅(α), by linear interpolation of
  λ_data(α) − t₉₅(α) between grid points.
- Report also, at each α_t, the fraction of mocks that the asymptotic thresholds 2.71 and 3.84 would exclude
  (their actual false-exclusion rates; 5 % is the target).
- Decision: the README quotes the calibrated α₉₅ as the 95 % limit, with the two asymptotic values kept as
  history. The supernova-preferred lower edge (α ≥ 5.1×10⁻³) remains excluded if the calibrated α₉₅ < 5.1×10⁻³.
  If t₉₅ cannot be bracketed on the grid (λ_data stays below t₉₅ up to α = 0.004), report "no calibrated limit
  below 0.004" instead.

## Limits stated in advance

The nuisance Λ̄ is fixed at its data best fit for the truth (not marginalised); Ω_m h² = 0.14 as in the committed run;
1,000 mocks give the 95th percentile to a few per cent; 10,000 template seeds, as in the committed run, so mock
likelihoods carry the same seed-averaging noise as the data.
