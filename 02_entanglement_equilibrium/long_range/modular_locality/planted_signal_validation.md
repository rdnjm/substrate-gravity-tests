# Planted-signal validation of the kernel-level locality test

Pre-registration: `docs/preregistrations/prereg_modular_locality.md` (version 1 saved first; version 2 after the v1
failure below). Code: `modular_locality_test.py` (`validate()`), helpers `mlt_hp.py`, `mlt_core.py`, `mlt_probes.py`;
criteria evaluated by `mlt_report.py`. Data: `planted_signal_validation.csv` (603 rows, v2) and
`planted_validation_v1_subset_alpha3.5_l16.csv` (67 rows, v1). N = 1024, lambda = 0.5, alpha = 3.25/3.5/3.75,
l = 16/32/64. Runtime of the v2 validation: 56 min (one kernel, BLAS threads).

## Version 1 (failed; logged)
Planted states were W_exact(lambda = 0) + [W_BW(0.5, alpha) - W_BW(0)] + D_loc + eta N. On the first cell
(alpha = 3.5, l = 16): PV0 passed, PV1 failed (21/48), PV2 failed (1/3 nulls "local"). The transplanted lambda = 0
remainder has BKM norm mu_perp = 3.4e-4 in its own state but 0.016 in the planted state's metric, so the
construction itself planted a non-local part of ~0.016 and the test measured it. The full v1 run was not done
because this cell alone exceeded the allowed failures. Version 2 changed only the planted construction (planted state =
BW state of the long-range chain + plant) and added gate G8 (baseline ratio) for the real run.

## Version 2: preregistered power criteria

| criterion | requirement | result | pass |
|---|---|---|---|
| PV0 round trip (45 states) | abs(phi_rt - phi) <= 1e-3, max abs(W_rec - W_true) <= 1e-30 | max abs dphi = 5.6e-16; max abs dW = 4.9e-171 | yes |
| PV1 recovery (432 cases, N1-N4) | abs(phi - phi_true) <= 0.02 + 0.1 phi_true in >= 95 % | 432/432; max error 9.9e-4 | yes |
| PV2 false positives (27 nulls) | "local reweighting" in >= 26 | 27/27 | yes |
| PV3 classification | verdict = verdict(phi_true) in >= 90 % (away from thresholds); reviewer cases non-local/mixed in >= 95 % | 432/432; reviewer 36/36 "non-local" | yes |
| PV4 range (alpha = 3.5, seed 0) | >= 7 of 8 classes right | 8/8 | yes |

Range classification (D90 = smallest D at which kernels of site range <= D, together with the local subspace, absorb
>= 90 % of the lambda-induced non-local squared norm):

| class (planted range) | rho_N | D90 at l = 16 / 32 / 64 | class assigned |
|---|---|---|---|
| N1 (separation 2-4) | 1 | 3 / 3 / 2 | fixed lattice range |
| N1 | 3 | 2 / 3 / 2 | fixed lattice range |
| N2 (separation 4-8) | 1 | 4 / 4 / 4 | fixed lattice range |
| N2 | 3 | 4 / 4 / 3 | fixed lattice range |
| N3 (separation >= l/4) | 1 | 12 / 16 / 24 | growing with l |
| N3 | 3 | 8 / 16 / 24 | growing with l |
| N4 (mirror pairs) | 1 | 13 / 25 / 49 | growing with l |
| N4 | 3 | 13 / 25 / 32 | growing with l |

(D90 = 13 / 25 / 49 at l = 16 / 32 / 64 means "beyond the largest grid value", i.e. not absorbed by any tested range;
the N4 entries 13, 25 and 49 are that case. N2's D90 = 4 below its
planted minimum separation shows that in the BKM metric short-range kernels absorb most of a separation-4-8 kernel's
norm: the range read-out is "the range needed", not the support of the planted entries.)

Recovered vs planted non-local share (medians over alpha, l, seeds; 18 cases per row):

| class | rho_N = 0.01 | 0.03 | 0.1 | 0.3 | 1 | 3 | reviewer |
|---|---|---|---|---|---|---|---|
| N1 phi_true / phi | 0.0103 / 0.0101 | 0.0308 / 0.0306 | 0.102 / 0.102 | 0.294 / 0.294 | 0.707 / 0.707 | 0.894 / 0.894 | - |
| N2 | 0.0106 / 0.0104 | 0.0317 / 0.0316 | 0.105 / 0.105 | 0.303 / 0.303 | 0.714 / 0.714 | 0.902 / 0.902 | - |
| N3 | 0.0106 / 0.0106 | 0.0319 / 0.0318 | 0.106 / 0.106 | 0.305 / 0.305 | 0.735 / 0.735 | 0.935 / 0.935 | 0.819 / 0.819 |
| N4 | 0.0106 / 0.0105 | 0.0317 / 0.0316 | 0.105 / 0.105 | 0.304 / 0.304 | 0.742 / 0.742 | 0.959 / 0.959 | 0.876 / 0.876 |
| N5 (hard case, reported only) | 0.0095 / 0.0094 | 0.0285 / 0.0283 | 0.095 / 0.094 | 0.271 / 0.271 | 0.650 / 0.650 | 0.815 / 0.815 | - |

The 3 % case (rho_N = 0.03) is measured as 0.028-0.032 and, by the preregistered thresholds, classified "local
reweighting" (phi <= 0.2): the test measures a 3 % non-local share; it does not call it non-local. The reviewer's
construction (planted kernel carrying 3 % of the bump response, i.e. roughly as large as the whole BW residual) is
classified "non-local" in all 36 cases.

## Probe-level attribution (reported, not a criterion)
For the same planted states, the bump/single-term probe attribution (E = E_loc + E_perp from the same BKM projection)
recovers only a small part of the planted non-local first-law contribution. Median capture kappa (fraction of the
planted non-local probe contribution that the probe-level split assigns to the non-local part): N1 0.07-0.17,
N2 0.10-0.16, N3 0.20-0.31, N4 0.06-0.14, N5 0.05-0.15. Example: N1 at rho_N = 1 carries a median 71 % of the probe
excess, but the probe-level non-local share is 13 %. This confirms the design pilot: Hamiltonian-bump probes have
modular responses close to the local subspace, so any probe-level local/non-local split assigns most of a non-local
kernel to the local part. Probe-level shares are therefore lower bounds on non-locality, not measurements of it.

## What this validation does and does not show
- It shows that the pipeline (high-precision Gamma -> W round trip, BKM projection, baseline subtraction, range
  read-out) recovers planted local/non-local decompositions with errors <= 1e-3 in phi and classifies planted ranges
  correctly, at the precision used (1200 bits, l <= 64).
- The planted states contain no lattice remainder of their own (their discrepancy is exactly the plant). The real
  states do: the lambda = 0 remainder is 96-97 % non-local, range <= 2, mu = 3.6e-4 / 9.0e-5 / 2.2e-5 at
  l = 16 / 32 / 64. The baseline subtraction in the real run is controlled by gate G8 (mu(0)/mu(lambda) <= 0.1), not by
  this validation.
- phi is defined in the BKM (state-distinguishability) metric. In that metric the separation-4-8 class is absorbed at
  D = 4: "range" here means the range of kernels needed to reproduce the state, not the support of individual entries.
