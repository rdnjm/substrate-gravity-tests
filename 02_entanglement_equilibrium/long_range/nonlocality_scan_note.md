# Non-locality scan of the geometric first-law residual (option 2)
Pre-registration: docs/preregistrations/prereg_nonlocality_scan.md (written before any lambda != 0 mismatch was computed).
Code: src/free_fermion_first_law.py, scripts/nonlocality_scan.py, scripts/nonlocality_size_check.py (exploratory).
Data: results/nonlocality_scan.csv, results/nonlocality_size_check.csv. Figure: figures/nonlocality_scan.png.

## Question
The geometric (Bisognano–Wichmann) first law holds on a critical free-fermion ring up to a lattice residual falling
as 1/ℓ². How non-local must the microscopic couplings be for a correction to fall more slowly and so stand out at
large regions? Couplings: J_1 = 1, J_r = λ r^-α (r ≥ 2), critical h = Σ J_r, λ ∈ {0.25, 0.5}, α ∈ {2.5, 3, 3.5, 5, 6}.

## Pre-registered outcome: hypothesis not supported as worded
| rule | measured | required | result |
|---|---|---|---|
| R1 baseline slope (l 16–64) | 2.06 | 2 ± 0.3 | pass |
| R2 alpha=5, lam=0.25 slope (l 16–64) | 3.65 | 2 ± 0.3 | fail |
| R2 alpha=6, lam=0.25 slope (l 16–64) | 0.51 | 2 ± 0.3 | fail |
| R2 alpha=5, lam=0.5 slope (l 16–64) | 4.77 | 2 ± 0.3 | fail |
| R2 alpha=6, lam=0.5 slope (l 16–64) | 2.06 | 2 ± 0.3 | pass |
| R3 alpha=2.5, lam=0.5 slope (l 32–128) | 1.55 | 0.5 ± 0.3 | fail |
| R3 alpha=3, lam=0.5 slope (l 32–128) | -0.03 | 1 ± 0.3 | fail |
| R3 alpha=3.5, lam=0.5 slope (l 32–128) | 1.33 | 1.5 ± 0.3 | pass |
| R4 alpha=2.5 lambda ratio at l=128 | 1.42 | 2 ± 0.4 | fail |
| R4 alpha=3 lambda ratio at l=128 | 1.77 | 2 ± 0.4 | pass |
| R5 N=2048 vs 1024, lam=0.0, alpha=inf: max |ratio-1| | 0.09 | ≤ 0.20 | pass |
| R5 N=2048 vs 1024, lam=0.5, alpha=3: max |ratio-1| | 0.57 | ≤ 0.20 | fail |

The baseline (R1) and its size-independence (R5, λ = 0) pass. The prediction that the *total* |residual| falls as
ℓ^-min(α-2, 2) fails in 7 of 12 checks.

## Why (secondary analysis, done after seeing the data)
1. **Two contributions of opposite sign.** Writing the signed residual as lattice baseline + long-range excess, the
   excess has the opposite sign to the lattice term for α ≥ 3 at ℓ ≥ 16. Where the two are comparable, |residual| dips
   or crosses zero, so a log-log slope of |residual| is not a meaningful exponent. This was a flaw in the pre-registered
   readout: it should have tested the signed excess over the λ = 0 baseline.
2. **The excess itself, where it converges, follows α − 2.**
   - α = 3.5: excess slope 1.34 (N = 1024, ℓ = 32–128) and 1.46 (N = 2048), predicted 1.5. Excess at N = 2048 vs 1024:
     ratio 1.00, 0.98, 0.94, 0.82 at ℓ = 16, 32, 64, 128. Linear in λ (ratio 1.85 at ℓ = 32, expected 2).
   - α = 5: slope 2.75–3.66 depending on the fit window (3.66 for ℓ = 16–48; predicted 3); below the lattice
     baseline at ℓ ≥ 64 for λ = 0.25 (|e|/|base| = 0.59, 0.47, 0.44 at ℓ = 64, 96, 128) but not for λ = 0.5
     (1.16, 0.98, 1.06).
   - α = 6: window-dependent (1.9–5.5; 5.44 / 5.47 for ℓ = 16–48 at λ = 0.5 / 0.25) and at the numerical precision
     floor beyond ℓ = 64; not determined.
   - The velocity correction of the dispersion (pilot) has exponents 0.60, 0.97, 1.37, 1.97, 2.00 for α = 2.5 … 6.
3. **α ≤ 3 is not converged.** At α = 3 the excess forms an ℓ-independent plateau (≈ −1.0e-3 at N = 1024) that halves
   at N = 2048 (ratio 0.43–0.62); at α = 2.5 the N = 2048 / 1024 ratio grows from 1.1 (ℓ = 16) to 3.2 (ℓ = 128).
   With couplings this long-ranged, rings of 1024–2048 sites are too small to show the ℓ-scaling; no exponent is claimed.

## What can and cannot be said
- Supported (one α value, N-converged, consistent with the dispersion mechanism): non-local couplings decaying as
  r^-α add a first-law correction ∝ λ ℓ^-(α-2), separate from the lattice ℓ^-2 term. It dominates at large ℓ only if
  α < 4. Evidence: α = 3.5 (clean), α = 5 (consistent, window-dependent). This is post hoc and needs a fresh
  pre-registered test of the signed excess, with N ≥ 2048 and more α values in 3 < α < 4.
- Not established: anything for α ≤ 3, where the finite-size effects at these ring sizes dominate.
- Physical reading (analogy, not a derivation): r^-α couplings make the dispersion non-analytic, with a relative
  velocity change of order (ka)^(α-2). For photons, a change linear in energy (α = 3 here) is bounded by GRB 090510
  timing to a length scale below l_Planck/1.2 (Abdo et al., Nature 462, 331–334, 2009). A substrate grain coarse
  enough to make the first-law correction visible would have to avoid producing such dispersion. [Review note,
  3 Dec 2026: this GRB bound applies to the linear case α = 3 only, which was not converged here; for 3 < α < 4,
  where the excess was confirmed, photon timing alone allows ~10²–10⁶ Planck lengths (README section 6).]
- Limits: 1+1 dimensions, free fermions (integrable), one bump shape (Gaussian, width 2), λ ≤ 0.5.


## Confirmation run (pre-registered: preregistrations/prereg_nonlocality_confirmation.md)
Corrected readout: signed excess e(ℓ) over the λ = 0 baseline at the same N; p from ℓ = 32–128. New, out-of-sample runs:
α = 3.25 and 3.75 (λ = 0.5 and 0.25) and every λ = 0.25 run, at N = 2048; α = 3.25, 3.75 at N = 1024 for convergence.

| rule | measured | required | result |
|---|---|---|---|
| C1 p(alpha=3.25), lam=0.5 | 1.14 | 1.25 ± 0.25 | pass |
| C1 p(alpha=3.75), lam=0.5 | 1.74 | 1.75 ± 0.25 | pass |
| C2 ordering p(3.25)<p(3.5)<p(3.75) | 1.14 < 1.46 < 1.74 | increasing | pass |
| C3 e(0.5)/e(0.25), alpha=3.25, l=32 | 1.83 | 2 ± 0.3 | pass |
| C3 e(0.5)/e(0.25), alpha=3.25, l=64 | 1.82 | 2 ± 0.3 | pass |
| C3 e(0.5)/e(0.25), alpha=3.5, l=32 | 1.85 | 2 ± 0.3 | pass |
| C3 e(0.5)/e(0.25), alpha=3.5, l=64 | 1.85 | 2 ± 0.3 | pass |
| C3 e(0.5)/e(0.25), alpha=3.75, l=32 | 1.87 | 2 ± 0.3 | pass |
| C3 e(0.5)/e(0.25), alpha=3.75, l=64 | 1.88 | 2 ± 0.3 | pass |
| C4 N-convergence alpha=3.25 (l 16,32,64) | 0.12 | ≤ 0.15 | pass |
| C4 N-convergence alpha=3.75 (l 16,32,64) | 0.04 | ≤ 0.15 | pass |
| C5 sign e<0 for l>=16 (all runs) | True | True | pass |

**Outcome: confirmed (C1–C4 pass; C5 also passes).**
- p = 1.14, 1.46, 1.74 for α = 3.25, 3.5, 3.75 (λ = 0.5), against α − 2 = 1.25, 1.50, 1.75; identical
  at λ = 0.25 (1.14, 1.47, 1.74). The (2048, 0.5, 3.5) rerun reproduces the earlier run exactly.
- The λ-ratio is 1.82–1.88, slightly below 2 at every α and ℓ: a ~7 % second-order contribution at λ = 0.5, within the
  pre-registered tolerance.
- Secondary: p − p_disp = −0.02, +0.10, +0.19; the excess approaches α − 2 more closely than the dispersion window exponent.

## Statement supported by this work
On a critical free-fermion ring (equal long-range hopping and pairing, λ ≤ 0.5, 3.25 ≤ α ≤ 3.75), couplings decaying as
r^-α add a correction to the geometric first law that is linear in λ, has the opposite sign to the lattice term, and
falls as ℓ^-(α-2). It decays more slowly than the lattice 1/ℓ² term, so it dominates at large regions, only for α < 4.
Not covered: α ≤ 3 (not converged at N ≤ 2048), α > 4 beyond α = 5 (window-dependent), other bump shapes, interacting
models, higher dimensions. The exponent is what the known subleading non-analytic dispersion of long-range Kitaev chains
(Vodola et al. 2014, 2016) suggests; the first-law measurement itself was not found in the literature (two searches).
