# Pre-registration: kernel-level locality test of the long-range first-law excess (version 2)
Version 1 was written and saved on 3 December 2026 before any long-range modular kernel was computed. Version 2 is
written after the version-1 planted-signal validation failed (log below) and before the full version-2 validation and
before any long-range modular kernel W_exact was computed. Observables, gates G1-G7, decision rules and power criteria
are unchanged except where marked "v2".

## Version-1 validation failure (logged)
Run on one grid cell (alpha = 3.5, l = 16, N = 1024; 67 planted cases), file
`planted_validation_v1_subset_alpha3.5_l16.csv`. The cell alone exceeds the allowed failure counts, so the full v1
validation was not run:
- PV0 passed (round trip |dphi| <= 6e-16, |W_rec - W_true| <= 4e-273).
- PV1 failed: 21 of 48 non-local cases within tolerance. For rho_N <= 0.1 the recovered phi sat at ~0.20 whatever the
  planted share (phi_true 0.010 -> phi 0.200).
- PV2 failed: 1 of 3 null cases "local reweighting" (edge 0.199, interior 0.886, random 0.257).
Cause: the v1 planted state W_exact(lambda = 0) + [W_BW(0.5, alpha) - W_BW(0)] carries the lambda = 0 lattice remainder
into a different state. In its own state that remainder has BKM norm mu_perp = 3.4e-4; in the planted state's metric it
is 0.016 (x47), because its large entries in near-pure entanglement modes, invisible in its own state, are not invisible
in another state. The construction therefore planted an unintended non-local part of size 0.016 and the test measured it.
This is a property of the planted construction, but it also shows that kernel discrepancies must be measured in the
metric of the state they belong to (as K1/K2 already do for the real data).

## v2 changes
1. Planted states: W_true = W_BW(0.5, alpha) + D_loc + eta N_c (the BW state of the long-range chain plus the plant).
   The baseline remains the real lambda = 0 kernel at the same N, l, analysed in its own metric, exactly as in the real
   run. (A quick check of this construction on the same cell, alpha = 3.5, l = 16, gave PV1 48/48 and 3/3 nulls local;
   it is logged here and repeated in the full v2 validation.)
2. New gate G8 (baseline ratio): the lambda-induced decomposition K2/K3 is interpreted only if mu(0)/mu(lambda) <= 0.1
   at the same N, l; otherwise the cell is reported as "baseline-limited" and the state-specific share
   phi_state = mu_perp(lambda)/mu(lambda) is given instead.
3. Reported alongside phi: phi_state = mu_perp/mu for every state.
4. Mirror class N4 uses only off-support pairs (x-x, y-y and x_i y_j with j > i; for the long-range chain every
   y_i x_j pair with j > i is a term of H), i.e. three of the four Majorana pairs of each mirror site pair.
5. N5 (reported only) is scaled with the same rho_N rule as N1-N4.

Written 3 December 2026, before the exact modular kernel W_exact was computed for any long-range (lambda != 0)
configuration. Replaces the response-level local-profile fit of `prereg_bookkeeping_decomposition.md` as the test of
"local reweighting vs non-local" (review finding F1: that fit labels planted non-local kernels "local").
Model as in `long_range/src/free_fermion_first_law.py` (Majorana ring, antiperiodic, J_1 = 1, J_r = lambda r^-alpha for
2 <= r <= N/2 - 1, h = sum_r J_r, v = 2 sum_r r J_r). Interval of l sites centred at N/2 (`Ring.interval`).

## Pilot already run (logged; nearest-neighbour or numerics only)
All on lambda = 0 (nearest-neighbour baseline), N = 1024, unless stated.
- Gamma at high precision from the Fourier sum (below) agrees with the repo's double-precision ground state to 1.6e-15 at
  N = 64 (lambda = 0; lambda = 0.5, alpha = 3.5) and N = 1024 (lambda = 0.5, alpha = 3.25), separations |d| <= 20.
  Only Gamma entries were compared for these long-range configurations; no long-range modular kernel was computed.
- W_exact (python-flint ball arithmetic): l = 16 / 32 / 64 at 1200 bits take 0.5 / 3 / 21 s; l = 64 fails to isolate the
  eigenvalues at 600 bits and succeeds at 1200 bits (largest entanglement energy 221.7; ball radius 2e-256). l = 128 at
  2400 bits takes 367 s (largest energy 451). l = 32 at 600 and 1200 bits: identical W.
- Convention check: (1/4) <W_exact, dGamma> reproduces the repo's S' = -(1/2) tr[artanh(i Gamma_A) i dGamma_A] to
  <= 4e-15 for the width-2 centred bump at l = 16 / 32 / 64.
- Design pilot (this changed the design, see "Why the observable is kernel-level"):
  (i) Frobenius (entrywise) projection of Delta W onto the local subspace: per-bump local and remainder parts are each
      940 / 3800 / 12900 times the BW residual (l = 16 / 32 / 64) and cancel; attribution is meaningless.
  (ii) BKM-metric projection: bump-level remainder carries 10-11 % of the residual norm, no cancellation, but random
      planted non-local kernels (off-support entries at separation 2-4, 4-8 or >= l/4) are 99.8-100 % absorbed into the
      local part at the bump level (capture 0.000-0.002, l = 16, lambda = 0 probes). Reason: the first-law excess of a
      probe m is G(Delta W, dW_m), with dW_m the probe's modular response; smooth Hamiltonian bumps have dW_m almost inside
      the local subspace, so no bump-level attribution can see a non-local kernel. The same holds for the range split
      by entries (sum of |per-separation parts| = 1e4-2e5 times their sum).
  (iii) Kernel-level BKM norms at lambda = 0: ||Delta W||_G / ||W_exact||_G = 3.6e-4 / 9.0e-5 / 2.2e-5 (l = 16/32/64,
      ~ l^-2); 96-97 % of it (in norm) lies outside the local subspace; nested range projections absorb > 99 % of that
      remainder with kernels of range <= 2 sites. Range analysis at l = 64 takes ~25 s.

## Definitions
- Majorana order x_0, y_0, x_1, y_1, ... (x_i = a_2i, y_i = a_2i+1). Gamma_jk = i<a_j a_k>.
- High-precision Gamma: Gamma_{x_m y_n} = -(1/N) sum_k e^{ik(m-n)} ahat(k)/|ahat(k)|, k = pi(2n+1)/N,
  ahat(k) = 2(h - sum_r J_r e^{-ikr}); phases evaluated as exact rationals (arb sin_cos_pi).
- Exact kernel: rho_A ~ exp(-K), K = (i/4) sum W_jk a_j a_k, W = 2 i artanh(i Gamma_A), computed by ball-arithmetic
  eigendecomposition of i Gamma_A (python-flint acb_mat.eig) at 1200 bits (l <= 64) or 2400 bits (l = 128).
  Exact first law: S' = (1/4) <W, dGamma>_F.
- BW kernel (repo placement P_mid): W_BW = (2 pi / v) sum_x beta(x) E_x, where E_x = sum over Hamiltonian terms t with
  both sites in A and midpoint x of 2 c_t (e_jk - e_kj) (on-site term plus every bond, including the long-range ones),
  beta = ring BW profile of `free_fermion_first_law.py`. Delta W = W_exact - W_BW.
- Local-reweighting subspace L = span{E_x}: kernels sum_x dbeta(x) h(x), h(x) = the model's own energy density at
  position x (integer and half-integer x; 2l - 1 directions). This is the object the repo's BW profile uses.
- Metric (BKM / relative-entropy Hessian at the exact rho_A): G(A, B) = (1/4) sum_kk' conj(A~_kk') F_kk' B~_kk',
  A~ = U^dag (-i A) U, i Gamma_A = U diag(nu) U^dag, F_kk' = (nu_k - nu_k')/(om_k - om_k'), om = 2 artanh(nu).
  ||dK||_G^2 is the second-order distinguishability of rho_A and the state with kernel K + dK. For every perturbation,
  |(1/4)<A, dGamma>| <= ||A||_G ||dW||_G (Cauchy-Schwarz), so ||Delta W_perp||_G bounds the non-local first-law
  violation for any perturbation of unit Fisher norm.
- Decomposition: Delta W = P Delta W + Delta W_perp, P = G-orthogonal projector onto L.
- "Non-local" = Delta W_perp. Range: L_D = L + {all kernels with site separation <= D}; r_D = Delta W - P_D Delta W
  (G-orthogonal, nested). Fixed lattice range: the non-local part is absorbed by L_D with D independent of l. Range
  growing with l: the D needed grows with l.

## Grid
Primary: N = 1024 (size of the repo's decomposition run); lambda = 0.5 with alpha in {3.25, 3.5, 3.75}, and the
nearest-neighbour baseline lambda = 0; l in {16, 32, 64}.
Secondary (reported, not decisive): N = 2048 (confirmation size) at l in {16, 32, 64}; l = 128 at N = 1024 and 2048
(kernel norms and centred bump only; the full range analysis at l = 128 needs a 32640^2 Gram matrix and is not run).

## Observables
Kernel level (primary). For each (lambda, alpha, N, l):
- K1  mu = ||Delta W||_G / ||W_exact||_G, mu_loc = ||P Delta W||_G / ||W_exact||_G, mu_perp likewise
  (mu^2 = mu_loc^2 + mu_perp^2).
- K2  lambda-induced parts at the same N, l: D_X = mu_X(lambda)^2 - mu_X(0)^2 for X in {all, loc, perp}.
  Non-local share phi = sqrt(max(D_perp, 0) / D_all). If D_all <= 0: "no lambda-induced discrepancy".
- K3  range (N = 1024, l = 16/32/64): D grid {0,1,2,3,4,6,8,12,16,24,32,48} restricted to D <= l - 2;
  s(D) = [||r_D(lambda)||^2/||W(lambda)||^2 - ||r_D(0)||^2/||W(0)||^2] / D_perp; D90 = smallest D with s(D) <= 0.1.
- K4  scaling: p_X = minus the least-squares log-log slope of sqrt(D_X) over l = 16-64 (N = 1024 and 2048) and
  32-128 (secondary).
Probe level (secondary; reported, not decisive; the pilot indicates no power for kernel locality).
- Probes: the repo's decomposition bump set (Gaussian 'mid' rule, widths 1.0, 1.5, 2.5, centres every 0.5 site from
  A - l/4 to B + l/4), the width-2 centred bump (confirmation probe), and single-term probes (the on-site term at each
  site from A - l/4 to B + l/4, and the nearest-neighbour bond starting at that site).
- For each probe, E = S' - K'_BW = E_loc + E_perp exactly, E_X = (1/4) <X, dGamma>. Normalised excess vector
  e_m = E_m(lambda)/||S'(lambda)|| - E_m(0)/||S'(0)|| over each probe set; phi_probe = ||e_perp|| / ||e||.
- Centred bump: r = E/K'_BW as in the repo; e = r(lambda) - r(0) = e_loc + e_perp; e_loc split further into an edge
  zone (positions within 3 sites of an end of A) and the interior. Exponents over l as in K4. Profile
  beta_eff/beta = 1 + (v/2 pi) dbeta/beta from P Delta W.
- Capture of planted non-local kernels at probe level (planted-signal section).

## Numerical gates (all reported, pass or fail)
- G1  high-precision Gamma_A vs the repo's double-precision ground state: max |diff| <= 1e-13.
- G2  kernel precision: ball radius of every W entry <= 1e-40 and |Im W| <= 1e-40; reconstruction
  U diag(tanh(om/2)) U^dag = i Gamma_A to <= 1e-13 (double); at l = 64 for lambda = 0 and for alpha = 3.25,
  W at 1.5x precision agrees to <= 1e-40. If eigenvalues cannot be isolated at 3600 bits, that l is declared
  unresolvable and dropped from the decision.
- G3  exact first law: (a) every probe: |(1/4)<W, dGamma> - S'_DK| <= 1e-9 max_m |S'_m| (S'_DK = repo formula, double);
  (b) four probes per (config, N, l) [width-2 centred bump; width-1 bump at A + 0.5; width-1 bump at B + 2; the on-site
  term at the centre site]: Richardson finite differences of the double-precision entropy (eps = 2e-3, 4e-3) agree
  with (1/4)<W, dGamma> to <= 2e-6 |S'| + 1e-12. Probes failing (a) are excluded from probe-level results and listed.
- G4  (1/4)<W_BW, dGamma> equals the repo's P_mid K'_geo to <= 1e-12 relative.
- G5  centred width-2 bump at N = 1024 (and N = 2048 where committed): dS and dK match the committed
  results/nonlocality_scan.csv or results/nonlocality_confirmation.csv to <= 1e-6 relative.
- G6  closure: E_loc + E_perp = E to <= 1e-12 relative; cond(Gram of L) <= 1e10; mu^2 = mu_loc^2 + mu_perp^2 to 1e-8.
- G7  range floor: increases of ||r_D||_G with D (which should not occur for nested spaces) must be <= 1e-6 ||W||_G;
  this sets the floor below which s(D) is treated as 0. If D_perp < 100 x (floor / ||W||_G)^2, the range class is
  "unresolved".

## Decision rules (per alpha, at N = 1024; N = 2048 and l = 128 reported alongside)
- Kernel-level verdict per (alpha, l): phi <= 0.2 -> "local reweighting"; phi >= 0.5 -> "non-local"; otherwise
  "mixed". (0.2 = twice the bump-level remainder share at lambda = 0, the same "2 x baseline" structure as the earlier
  rule; it is above the 3 % reviewer level by design: a 3 % non-local share is measured, not classified as non-local.)
- Range class per alpha (from D90 at l = 16, 32, 64): "fixed lattice range" if D90(64) <= 8 and
  D90(64) <= D90(16) + 2; "growing with l" if D90(32) >= 8 and D90(64) >= 16; otherwise "intermediate".
- Scaling: part X in {loc, perp} carries the l^-(alpha-2) scaling at kernel level if D_X >= 0.5 D_all at every l and
  |p_X - p_e| <= 0.25, where p_e is the exponent of the probe-level centred-bump excess |e| over the same l window and N.
  Both or neither are reported as such. p_e is compared with alpha - 2 and with the repo's p (reported only).
- Probe level (reported, not decisive): "local part carries the probe excess" if |e_loc| >= 0.9 |e| at every l; edge
  or interior carries it if |e_part| >= 0.5 |e_loc| at every l and its exponent is within 0.25 of p_e.

## Planted-signal validation (run before the real long-range kernels)
States: for alpha in {3.25, 3.5, 3.75}, l in {16, 32, 64}, N = 1024,
  W_true = W_BW(0.5, alpha) + D_loc + eta N_c   (v2; v1 used W_exact(0) + [W_BW(0.5, alpha) - W_BW(0)] as base).
- D_loc = sum_x dbeta(x) E_x^(0.5, alpha) with dbeta/beta = 0.10 exp(-u/1.5) + 0.01, u = distance in sites from the
  nearest end of A ("edge", primary); null-only extra profiles: 0.01 cos(pi (x - c)/l) ("interior") and 0.01 xi_x,
  xi ~ N(0,1) ("random").
- Non-local classes (random N(0,1) entries on Majorana pairs that are not terms of H, seeds 0 and 1):
  N1 separation 2-4 sites (fixed short range); N2 separation 4-8 (fixed band); N3 separation >= l/4 (growing);
  N4 mirror pairs (x, l-1-x), all four Majorana pairs (growing; the reviewer's construction).
  N5 (hard case, reported only): bonds of H with r >= 4 inside A reweighted term by term, dbeta_t = 0.1 beta(x_t) xi_t.
- Amplitude: eta set so that ||eta N_c||_G / ||D_loc||_G = rho_N in {0.01, 0.03, 0.1, 0.3, 1, 3} (lambda = 0 metric).
  Reviewer case: eta such that the probe-level contribution of eta N_c over the bump set is 3 % of ||S'|| (N3, N4).
- Truth: phi_true = ||(1 - P)(D_loc + eta N)||_G / ||D_loc + eta N||_G in the planted state's metric.
  Recovered: phi from the identical pipeline (planted state as the lambda data, the real lambda = 0 kernel as baseline).
- Numerics path: all cases use W_true directly (metric from the double-precision eigendecomposition of i W_true, which
  is well conditioned). A full round trip (Gamma_true = tanh map of W_true at high precision, then W recomputed at high
  precision from Gamma_true) is run for N1 and N3 at rho_N in {0, 0.03, 1}, seed 0, every (alpha, l).
Power criteria (all must pass before the real run):
- PV0 round trip: |phi(round trip) - phi(direct)| <= 1e-3 and max |W_rec - W_true| <= 1e-30 for every round-trip case.
- PV1 recovery: |phi - phi_true| <= 0.02 + 0.1 phi_true in >= 95 % of planted cases (N1-N4, all rho_N, alpha, l, seeds).
- PV2 false positives: null cases (no N; 3 profiles x 3 alpha x 3 l = 27): "local reweighting" in >= 26 of 27.
- PV3 classification: the verdict equals the verdict implied by phi_true in >= 90 % of N1-N4 cases whose phi_true is
  not within 0.03 of a threshold; the reviewer cases are "non-local" or "mixed" in >= 95 %.
- PV4 range: at alpha = 3.5, seed 0, rho_N in {1, 3}: N1, N2 -> "fixed lattice range"; N3, N4 -> "growing with l";
  >= 7 of 8 correct.
- Reported, not a criterion: probe-level capture kappa = <e_perp,rec, a>/<a, a>, a = probe contribution of eta N_c.
If any of PV0-PV4 fails: log it, revise the method, write version 2 of this file, re-validate, then run.

## Limits stated now
- The test answers whether the exact modular kernel differs from the best local reweighting of h(x) in the BKM
  (state-distinguishability) metric. Other metrics weight kernel directions differently; the Frobenius metric was
  rejected in the pilot because of cancellations, not because it gives a different answer.
- One lambda (0.5), three alpha, l <= 64 for the decision; N = 1024 primary.
- "Local" is relative to the model's own energy density h(x) with the repo's midpoint placement. A different placement
  (e.g. split) defines a different subspace; not tested here.
