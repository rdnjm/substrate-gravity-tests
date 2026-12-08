# Pre-registration: is the long-range first-law excess just dispersion ('prism test')?
Written before any wavelength-matched quantity was computed. Data reused: results/nonlocality_confirmation.csv,
nonlocality_scan.csv, nonlocality_size_check.csv (S' and K'_geo per run; those residuals were already seen).

## Test
Replace the k -> 0 velocity v in K_geo = (2 pi / v) sum beta(x) e(x) with a wavelength-matched velocity v_eff(k*).
Because v enters only as a prefactor, the new residual is exactly r' = (1 + r) v_eff / v - 1 (no new simulation).
Apply the same replacement to the lambda = 0 baseline (lattice dispersion eps = 4 sin(k/2), v_eff/v = sin(k/2)/(k/2)),
then excess' = r'(lambda, alpha) - r'(0).
Dispersion: eps(k) = 2 |sum_r J_r (1 - e^{ikr})| with the same truncated couplings as the ring (r <= N/2 - 1).

## Choices fixed now
Primary: phase velocity v_eff = eps(k*)/k* at k* = pi/l.
Sensitivity (reported, not decisive): group velocity d eps/dk at k* = pi/l; phase velocity at k* = pi/(2l) and 2 pi/l.
No other k* is tried, and k* is not fitted.

## Decision (N = 2048, lambda = 0.5, alpha in {3.25, 3.5, 3.75}, l in {32, 48, 64, 96, 128})
D1 'prism explains it': |excess'| <= 0.25 |excess| at every (alpha, l).
D2 'leftover survives': otherwise; report excess'/excess, its sign, and its fall-off exponent over l = 32–128.
Expectation stated in advance: v_eff < v here (pilot), which makes K' larger and pushes the residual more negative, i.e.
the same sign as the measured excess; the scalar 'prism' may therefore overshoot rather than cancel.

## Interpretation fixed now
This is a free-fermion calculation, so any leftover is still standard physics. A leftover would mean the excess is not
captured by a single wavelength-dependent velocity in the Bisognano–Wichmann form (for example, non-local terms in the
exact modular Hamiltonian), not that it lies outside known physics.
