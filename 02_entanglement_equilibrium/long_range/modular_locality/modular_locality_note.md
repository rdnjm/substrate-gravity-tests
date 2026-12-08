# Kernel-level locality test of the long-range first-law excess

Pre-registration: `docs/preregistrations/prereg_modular_locality.md` (v1 saved before any long-range modular kernel was
computed; v2 after the v1 planted-signal validation failed, also before any long-range kernel). Validation:
`planted_signal_validation.md` / `.csv`. Code: `modular_locality_test.py` with helpers `mlt_hp.py` (high-precision
Gamma and exact kernel, python-flint ball arithmetic), `mlt_core.py` (BKM metric, projections, nested range projections),
`mlt_probes.py` (Daleckii-Krein responses), `mlt_report.py`, `make_modular_locality_outputs.py`. Results:
`modular_locality_results.csv` (32 rows), `g3b_rerun_per_l_probes.csv`, figure `modular_locality.png`.

## Question and why the old test could not answer it
Review finding F1: the response-level local-profile fit (`decomposition_fit.py`) gives the same held-out error for the
real responses and for responses with a planted 3 % non-local term, so "excess = local edge reweighting" was not
established. This test works on the exact modular kernel instead.

Free fermions: rho_A ~ exp(-K), K = (i/4) sum W_jk a_j a_k, W = 2 i artanh(i Gamma_A). The first law is exact,
S' = (1/4)<W, dGamma>, and the BW residual of any probe is E = (1/4)<W - W_BW, dGamma>, linear in Delta W = W - W_BW.
"Local reweighting" = span{E_x}: kernels sum_x dbeta(x) h(x), h(x) the model's own energy density (on-site term and all
bonds, long-range ones included, at midpoint x; the repo's P_mid placement); 2l - 1 directions out of l(2l - 1).

Design pilot on the nearest-neighbour chain (logged in the prereg) changed the plan in one respect:
- An entrywise (Frobenius) projection splits each probe's residual into local and non-local parts 10^3-10^4 times larger
  than the residual, which cancel. Not usable.
- In the BKM metric (the Hessian of the relative entropy at rho_A; ||dK||_G measures how distinguishable the state with
  kernel K + dK is) the split does not cancel, but a probe's residual is E = -G(Delta W, dW_m), with dW_m the probe's
  own modular response. For smooth Hamiltonian bumps dW_m lies almost inside the local subspace, so any probe-level
  split assigns most of a non-local kernel to the local part. The pilot measured 0-0.2 % capture of random planted
  non-local kernels; the full validation measured 5-31 % (median per class).
So the decisive observable was moved to the kernel itself: the BKM-orthogonal decomposition
Delta W = P Delta W + Delta W_perp, its norms relative to ||W||_G, and nested projections onto local + range-D kernels.
The per-probe attribution the task proposed is still computed and reported, as a secondary, lower-bound quantity.

## Precision
Gamma_A from the exact Fourier sum with rational phases (arb `sin_cos_pi`), W from a ball-arithmetic
eigendecomposition of i Gamma_A at 1200 bits (l <= 64) or 2400 bits (l = 128). The largest entanglement energy is
222 at l = 64 and 451 at l = 128 (1 - nu ~ e^-222), far beyond double precision (the repo's T1 panels clip at
NU_CLIP = 1 - 1e-13). All l = 16-128 were resolvable; none was dropped.

## Gates (all reported)
| gate | requirement | outcome |
|---|---|---|
| G1 Gamma_A vs repo double ground state | <= 1e-13 | max 3.7e-15, pass (32/32) |
| G2 kernel precision | ball radius, Im W <= 1e-40; reconstruction <= 1e-13; 1.5x precision check at l = 64 | radius <= 4.8e-252, Im <= 1.3e-261, reconstruction <= 7.8e-16; 1800 vs 1200 bits differ by <= 3.4e-256 (lambda = 0 and alpha = 3.25): pass |
| G3a exact first law, every probe (774 per config at l = 64) | <= 1e-9 max S' | max 2.1e-12, 0 probes excluded: pass |
| G3b finite differences, 4 probes per (config, N, l) | <= 2e-6 S' + 1e-12 | centred bump 32/32 and centre-site term 12/12 pass; **edge and outside probes failed 15 of 24 checks** (see below) |
| G4 BW pairing vs repo `placement_weights('mid')` | <= 1e-12 | max 3.9e-13, pass |
| G5 centred bump vs committed CSVs | <= 1e-6 relative | dS <= 3.5e-8, dK <= 5.7e-7, pass (32/32) |
| G6 closure, cond, Pythagoras | 1e-12; 1e10; 1e-8 | closure max **1.9e-8** at lambda = 0 and 6.1e-10 at lambda = 0.5 (fails the 1e-12 wording; at lambda = 0 the residual is 1e-6-1e-4 of S' and round-off in S - K_BW dominates); cond <= 1.5e6; Pythagoras <= 4.2e-14 |
| G7 range floor | nested norms non-increasing to 1e-6 ||W|| | lambda = 0.5: monotone; lambda = 0: increases <= 4.3e-7 ||W|| (inside the floor): pass |
| G8 baseline ratio | mu(0)/mu(lambda) <= 0.1 | 4.7e-5 to 4.3e-3, pass (24/24) |

G3b failure: in the implementation the edge (width 1 at A + 0.5) and outside (width 1 at B + 2) probes were placed at the
l = 64 interval for every l. At l = 16 and 32 they therefore sit 16-24 sites outside the interval, |S'| ~ 1e-6, and the
tolerance (1.7e-12 to 1.5e-11) is below the finite-difference round-off floor (FD with eps = 1e-3 and 2e-3 differ by up to
2e-10). Rerun with the probes placed at each l's own edge (`g3b_rerun_per_l_probes.csv`): 16/16 pass, differences
2e-12 to 1e-10 against tolerances 1.7e-8 to 1.3e-7. No probe failed G3a, so no probe was excluded.

## Results (N = 1024 primary; N = 2048 agrees to <= 1.4e-3 relative in mu and <= 3.1e-4 in phi; l = 128 secondary)
mu = ||Delta W||_G/||W||_G (kernel-level BW discrepancy); phi = sqrt(D_perp/D_all), the non-local share of the
lambda-induced discrepancy; D90 = range (sites) needed to absorb 90 % of its non-local squared norm.

| alpha | l | mu | mu_loc | mu_perp | phi | verdict | D90 | edge beta_eff/beta | centre beta_eff/beta - 1 |
|---|---|---|---|---|---|---|---|---|---|
| 3.25 | 16 | 0.1355 | 0.1336 | 0.0225 | 0.166 | local reweighting | 2 | 1.1921 | 1.59e-2 |
| 3.25 | 32 | 0.1274 | 0.1258 | 0.0201 | 0.158 | local reweighting | 2 | 1.1919 | 6.76e-3 |
| 3.25 | 64 | 0.1205 | 0.1191 | 0.0186 | 0.155 | local reweighting | 2 | 1.1918 | 2.80e-3 |
| 3.25 | 128 | 0.1148 | 0.1134 | 0.0176 | 0.153 | (local reweighting) | - | 1.1918 | 1.09e-3 |
| 3.5 | 16 | 0.1058 | 0.1039 | 0.0200 | 0.189 | local reweighting | 2 | 1.1416 | 7.88e-3 |
| 3.5 | 32 | 0.0995 | 0.0978 | 0.0182 | 0.183 | local reweighting | 2 | 1.1414 | 2.86e-3 |
| 3.5 | 64 | 0.0942 | 0.0926 | 0.0170 | 0.181 | local reweighting | 2 | 1.1413 | 1.01e-3 |
| 3.5 | 128 | 0.0897 | 0.0882 | 0.0162 | 0.180 | (local reweighting) | - | 1.1412 | 3.3e-4 |
| 3.75 | 16 | 0.0838 | 0.0819 | 0.0176 | 0.211 | mixed | 2 | 1.1073 | 4.04e-3 |
| 3.75 | 32 | 0.0789 | 0.0772 | 0.0163 | 0.207 | mixed | 2 | 1.1070 | 1.25e-3 |
| 3.75 | 64 | 0.0747 | 0.0731 | 0.0153 | 0.206 | mixed | 2 | 1.1069 | 3.7e-4 |
| 3.75 | 128 | 0.0711 | 0.0696 | 0.0146 | 0.205 | (mixed) | - | 1.1069 | 9.8e-5 |

Nearest-neighbour baseline: mu = 3.6e-4 / 9.0e-5 / 2.2e-5 / 5.4e-6 (l = 16/32/64/128, ~l^-2), 96-98 % of it
non-local in norm, absorbed by kernels of range <= 2 sites; BKM-projected profile beta_eff/beta = 1 to within 1e-4.

Preregistered verdicts:
1. Kernel-level verdict: alpha = 3.25 and 3.5 "local reweighting" at every l (phi = 0.153-0.189); alpha = 3.75
   "mixed" at every l (phi = 0.205-0.211, 0.005-0.011 above the 0.2 threshold). In squared norm the non-local part
   carries 2.4-4.4 % of the lambda-induced discrepancy. The alpha = 3.75 verdict rests on a margin smaller than any
   reasonable uncertainty in where the threshold should sit; the numbers, not the label, are the result.
2. Range class: D90 = 2 at l = 16, 32, 64 for every alpha, so "fixed lattice range". The non-local share left beyond
   D = 2 is 2.3-7.2 %, beyond D = 6 0.05-0.45 % (it grows slightly with l: 0.21 % -> 0.45 % at alpha = 3.25).
3. Kernel-level scaling: the local part dominates (D_loc >= 0.956 D_all) but mu is almost l-independent
   (exponent 0.08), not l^-(alpha-2) (p_e = 1.22 / 1.59 / 1.91 over l = 16-64): neither kernel part carries the
   scaling in the preregistered sense. The kernel discrepancy is dominated by an l-independent edge reweighting.
4. Probe level (secondary): the local part carries >= 90 % of the centred-bump excess at every l = 16-64 (minimum 0.905, alpha = 3.75, l = 64, N = 2048) (>= 83 %
   including l = 128); bump-set non-local share 1.3-1.6 %, single-term probes 11-17 %. Edge vs interior: not decided
   at l = 16-64 under the rule (at l = 16 the 3-site edge zone and the interior have opposite signs; alpha = 3.25 changes
   sign between l = 16 and 32). Over l = 32-128 the interior part carries it: |e_int| >= 0.92 |e_loc|, exponents
   0.91 / 1.35 / 1.72 (N = 1024) and 1.11 / 1.48 / 1.83 (N = 2048) against p_e = 0.95 / 1.33 / 1.64 and
   1.14 / 1.46 / 1.74. The edge part is <= 8 % of e_loc at l >= 32 and <= 3 % at l >= 64.

Consistency checks against the repo: p_e over l = 32-128 is 1.143 / 1.461 / 1.737 at N = 2048 (repo confirmation run:
1.14 / 1.46 / 1.74) and 0.946 / 1.334 / 1.639 at N = 1024 (repo p_ref 0.95 / 1.34 / 1.64). The kernel-level edge values
1.192 / 1.141 / 1.107 agree with the repo's response-level site-ansatz fit (1.194 / 1.145 / 1.111) to 0.002-0.004.

Post hoc observation (not preregistered): the interior reweighting amplitude at the interval centre,
beta_eff/beta - 1, falls as l^-p with p = 1.23 / 1.47 / 1.72 (N = 2048, l = 16-64) and 1.26 / 1.50 / 1.78
(l = 32-128), close to alpha - 2 = 1.25 / 1.50 / 1.75, while the edge value is constant to 3e-4. The centred-bump
excess scaling therefore tracks the interior profile, which the centred bump samples, not the edge.

## Reading
- The exact modular Hamiltonian of the long-range chain is, in the state-distinguishability metric, mostly a local
  reweighting of the model's own energy density: 96-98 % of the squared BKM distance to BW is removed by choosing
  beta_eff(x). The best beta_eff has an l-independent rise at the entangling edges (+19 / +14 / +11 % on the outermost
  site) and an interior rise that decays roughly as l^-(alpha-2).
- The remaining 15-21 % (norm) / 2.4-4.4 % (squared norm) is not a reweighting of h(x) but consists of kernel terms
  of range <= 2 sites; it does not grow in range with l. In that sense the long-range couplings do not produce a
  non-local modular Hamiltonian beyond a fixed lattice range.
- The l^-(alpha-2) excess of the confirmation bump sits, at probe level, in the local part, specifically in the
  interior reweighting. The probe-level split is a lower bound on non-local content (validation: probes capture
  5-31 % of a planted non-local contribution), so this statement concerns how the bump sees the kernel, not the
  kernel itself; the kernel-level statement is the one above.

## Relation to lattice modular-Hamiltonian results (retrieved and read: arXiv 1703.08126, 1902.04474, 1807.01322)
- Eisler & Peschel, J. Phys. A 50, 284003 (2017): for the critical hopping chain (an XX / number-conserving
  free-fermion chain, not the Majorana/Ising chain used here) the exact entanglement Hamiltonian has a nearest-neighbour
  profile equal to the parabola times a hypergeometric factor rising from 1 at the ends to about 1.076 in the middle,
  plus hopping to more distant neighbours (third, fifth, ... at half filling) that vanishes like a power of the
  parabola near the ends and is concentrated in the middle; these deviations persist for large intervals. Their
  deviation from the conformal profile is thus interior-enhanced, not edge-localised.
- Eisler, Tonni & Peschel, J. Stat. Mech. (2019) 073101: the conformal (BW) weight is recovered in the continuum
  limit only when the hopping to distant neighbours is included; the individual lattice amplitudes are not conformal.
- Giudici, Mendes-Santos, Calabrese & Dalmonte, PRB 98, 134403 (2018): the lattice BW Hamiltonian is not exact in
  general (free-fermion results show small deviations and small longer-range terms); for the critical transverse-field
  Ising chain local correlators from the BW Hamiltonian deviate at the ~0.5 % level, with the largest deviations near
  the entangling boundary.
Our nearest-neighbour baseline is consistent with this picture in kind (non-BW, short-range extra terms; a small,
~l^-2 distance in BKM norm). None of the three papers treats r^-alpha couplings, and none reports an edge-localised
reweighting of 11-19 %; the edge rise found here appears only with the long-range couplings (lambda = 0 edge value
1.00004 at l = 16). It should be described as a measured property of this long-range chain, consistent with known
lattice deviations from BW, not as a result taken from these papers.

## Version 3: wider coupling and α range (4 Dec 2026)

Pre-registered in [`prereg_modular_locality_v3.md`](../../../docs/preregistrations/prereg_modular_locality_v3.md) before
any of these kernels was computed. Driver `scripts/modular_locality_v3.py` (reuses the v2 code unchanged); results
`results/v3/real_v3.csv`, `planted_v3.csv`, `v3_summary.txt`, `run_log.txt`. N = 1024, ℓ = 16/32/64, centred-bump
probe only (no N = 2048, no ℓ = 128). λ = 0 baseline recomputed: identical to v2 (μ = 3.6×10⁻⁴ at ℓ = 16).

- **Planted checks:** 8 of 8 configurations validated (all nulls "local", every non-null recovered, reviewer cases
  "non-local").
- **Gates:** G1 ≤ 1×10⁻¹⁴, ball radius ≤ 10⁻²⁷¹, reconstruction ≤ 7×10⁻¹⁶, G3a ≤ 3.5×10⁻¹³ with no failing probe,
  G4 ≤ 1.2×10⁻¹⁴, G3b (centred) pass, G8 pass. **G6 closure fails as worded** (1.1×10⁻¹⁰ against 10⁻¹²), as in v2
  (1.9×10⁻⁸); the Pythagorean check holds to 7×10⁻¹⁵ and cond ≤ 1.7×10⁵.

Non-local share φ (BKM metric), ℓ = 16 / 32 / 64 (v2 values for λ = 0.5, α = 3.25–3.75 included for comparison):

| λ (rows), α (columns) | 3.0 | 3.25 | 3.5 | 3.75 | 3.9 |
|---|---|---|---|---|---|
| 0.25 | – | 0.152 / 0.143 / 0.139 | 0.177 / 0.170 / 0.167 | 0.201 / 0.195 / 0.194 | – |
| 0.5 | 0.143 / 0.134 / 0.129 | 0.166 / 0.158 / 0.155 (v2) | 0.189 / 0.183 / 0.181 (v2) | 0.211 / 0.207 / 0.206 (v2) | 0.223 / 0.220 / 0.219 |
| 1.0 | – | 0.194 / 0.187 / 0.184 | 0.213 / 0.208 / 0.207 | 0.231 / 0.228 / 0.228 | – |

Pre-registered questions:
- **λ-robust: no.** At α = 3.25 every λ gives "local reweighting". At α = 3.5 the verdict is "local" at λ = 0.25 and
  0.5 and "mixed" at λ = 1.0 (φ = 0.207–0.213). At α = 3.75 it is "local" at λ = 0.25 for ℓ ≥ 32 (0.194–0.195; "mixed"
  at ℓ = 16 by 0.001) and "mixed" at 0.5 and 1.0. The verdict labels change because φ rises smoothly with λ (by
  0.03–0.05 from λ = 0.25 to 1.0) across the 0.2 threshold, not because of a qualitative change.
- **α trend: yes.** At λ = 0.5, ℓ = 64: φ = 0.129, 0.155, 0.181, 0.206, 0.219 for α = 3.0, 3.25, 3.5, 3.75, 3.9,
  monotonically increasing.
- **Range: fixed lattice range in every configuration** (D90 = 2 sites, 3 at λ = 0.5, α = 3.0 for ℓ ≥ 32).

Reading: across a fourfold range of coupling and α = 3.0–3.9, 95–98 % of the λ-induced kernel discrepancy (squared
BKM distance, 1 − φ² with φ = 0.13–0.23) is a local reweighting of the energy density, and the remainder has a fixed
range of 2–3 sites. φ is
far from the "non-local" line (0.5) everywhere; "mixed" marks the upper part of a smooth trend in λ and α. The
v2 conclusion ("local reweighting with a short fixed-range remainder") holds in that sense; the 0.2 label boundary is
crossed at strong coupling or α ≳ 3.6.

Hilbert–Schmidt φ (secondary, as pre-registered): 0.14–0.25 at ℓ = 16 and 64 but 0.44–0.60 at ℓ = 32 in every
configuration. The ℓ = 32 jump in this metric, which weights nearly pure entanglement modes most, is not seen in the
BKM metric; it is reported, not interpreted.

## Limits
- One coupling strength (lambda = 0.5), three alpha, l <= 64 for the decision (128 secondary), N = 1024 and 2048.
- Metric dependence: the conclusions are in the BKM metric; the Frobenius metric was rejected for cancellations.
- "Local" is relative to h(x) with midpoint placement; a different placement defines a different subspace (untested).
- The planted validation contains no lattice remainder of its own; the real baseline is handled by G8.
- The alpha = 3.75 "mixed" verdict lies 0.005-0.011 above the 0.2 threshold.
- The interior-profile scaling is post hoc.
- Two implementation deviations from the prereg are logged above: G3b probe placement (rerun passes) and G6 closure
  tolerance (1.9e-8 vs the 1e-12 wording).
