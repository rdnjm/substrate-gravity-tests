# Prism test: is the long-range first-law excess just dispersion?
Pre-registration: docs/preregistrations/prereg_prism_test.md. Code: scripts/prism_test.py (post-processing of the saved
S', K'_geo). Data: results/prism_test.csv. Figure: figures/prism_test.png.

## Test
Replace the k -> 0 velocity v in K_geo with the dispersion velocity at the interval's wavelength, v_eff(k = pi/l). Since v
enters as a prefactor, r' = (1 + r) v_eff/v - 1, applied identically to the lambda = 0 lattice baseline.
If the excess were a 'prism' (a wavelength-dependent light speed), this would remove it.

## Result: the prism does not explain the excess (D1 fails in every case)
| velocity variant | alpha | excess' / excess (l = 32–128) | sign | exponent of excess' | D1 |
|---|---|---|---|---|---|
| phase, k=π/ℓ | 3.25 | 6.2–6.6 | kept | 1.16 | fail |
| phase, k=π/ℓ | 3.5 | 4.2–4.8 | kept | 1.38 | fail |
| phase, k=π/ℓ | 3.75 | 3.6–4.5 | kept | 1.58 | fail |
| group, k=π/ℓ | 3.25 | 12.1–13.2 | kept | 1.13 | fail |
| group, k=π/ℓ | 3.5 | 8.4–10.0 | kept | 1.34 | fail |
| group, k=π/ℓ | 3.75 | 7.5–10.1 | kept | 1.52 | fail |
| phase, k=π/2ℓ | 3.25 | 3.2–3.5 | kept | 1.19 | fail |
| phase, k=π/2ℓ | 3.5 | 2.3–2.4 | kept | 1.43 | fail |
| phase, k=π/2ℓ | 3.75 | 1.9–2.1 | kept | 1.66 | fail |
| phase, k=2π/ℓ | 3.25 | 12.1–13.3 | kept | 1.11 | fail |
| phase, k=2π/ℓ | 3.5 | 8.7–10.8 | kept | 1.31 | fail |
| phase, k=2π/ℓ | 3.75 | 8.0–11.4 | kept | 1.48 | fail |

- In every variant the substitution makes the excess **larger** (2–13 x) with the same sign; it never cancels it.
- Reason: every velocity the dispersion offers is slower than v(k -> 0) (max phase-velocity ratio 1.000000 at k -> 0;
  max group-velocity ratio 0.999986–0.999999 over 0 < k < pi). A slower velocity enlarges K'_geo, and the residual is
  already negative. Cancelling it would need v_eff/v = 1.0001–1.0022, i.e. a faster velocity, which no wavelength
  provides. This conclusion does not depend on the choice k = pi/l.
- Diagnostic: excess / (long-range part of delta v/v) = 0.18–0.38 (primary variant), drifting with alpha
  and l. The excess has the same sign as the velocity shift and a similar fall-off (p = 1.14 / 1.46 / 1.74 against the
  dispersion window exponents 1.16 / 1.36 / 1.55 at N = 2048; 1.17 / 1.37 / 1.55 at N = 1024, as quoted in
  `prereg_nonlocality_confirmation.md`), but it is not a fixed multiple of it, and a pure velocity swap would
  require the coefficient to be -1.

## What this means
- The excess is not a wavelength-dependent light speed inserted into the Bisognano–Wichmann formula. It is a change in the
  *shape* of the modular Hamiltonian, not only in its overall speed. Its scaling exponent still tracks the dispersion
  (both come from the same non-analytic k^(alpha-1) term), so dispersion sets *how fast* it falls off but not *what it is*.
- It is still standard physics: this is an exact free-fermion calculation. The leftover is beyond the scalar 'prism'
  picture, not beyond known physics. The likely carrier is the non-local part of the exact entanglement (modular)
  Hamiltonian, which long-range couplings are known to generate in lattice free-fermion models; this was not computed here.

## Next test (not run)
Split the excess using the first law, which is exact: S' = delta<K_exact>, so excess = delta<K_exact - K_geo> - baseline.
Decompose K_exact - K_geo into (a) a reweighted local energy density (BW profile with a different weight function) and
(b) genuinely non-local terms, and measure each part's contribution. Caveat: the exact modular Hamiltonian is numerically
ill-conditioned (an earlier check resolved it only for l = 8 in double precision), so this needs extended-precision
arithmetic or the first-law identity in its derivative form.
