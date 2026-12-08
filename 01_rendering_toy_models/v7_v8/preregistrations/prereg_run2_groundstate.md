# Pre-registration: Run 2 (ground-state setting), substrate model v8
Written before any outcome statistic was computed. A structural pilot (N = 8, 12) was run first and found:
(i) exact ground state matches the free-fermion energy to 2e-14; (ii) first-order energy change of any kick on the
ground state is zero (|dE_odd| < 2e-13); (iii) the X-kick (Z2-even) changes MI at first order, Y/Z kicks (Z2-odd)
only at second order (first-order dI = 1e-14). The design below follows from (ii)-(iii).

## Model
Ring of N qubits, H = sum_b J_b Z_b Z_{b+1} + h sum_i X_i, J = 1, h = 1.05 (correlation length 1/ln(1.05) ~ 20 sites,
so N <= 18 is effectively critical). Exact ground state (Lanczos). Exact real-time evolution (Krylov expm_multiply).
Geometry: two-site mutual information, as in v7.

## Stage A - benchmarks (must pass before Stage B/C are interpreted)
A1. Ground-state energy vs free-fermion formula E0 = -sum_k sqrt(J^2 + h^2 - 2Jh cos k), k = pi(2n+1)/N:
    |difference| < 1e-9 for N = 10..18.
A2. Central charge at h = J from S(l) = (c/3) ln[(N/pi) sin(pi l/N)] + c1 (natural log), fit over 2 <= l <= N-2:
    c within 5 % of 1/2 at the largest N (18); report c(N) for N = 10..18 and c at h = 1.05.
A3. Light cone at h = 1.05: first-order MI response to an X kick on site 0, arrival time t_r at distance r
    (first time |dI(0,r)| exceeds 10 % of its maximum over t <= N/4), linear fit for r = 2..N/2-1:
    front velocity within 20 % of v_max = 2 min(J, h) = 2 (Calabrese, Essler, Fagotti, arXiv:1204.3911).

## Stage B/C - does the geometry response track the injected energy?
Kicks: U = exp(-i theta K), K = sum_a n_a G_a, G = {Y0, Z0, Y1, Z1} (Z2-odd), whitened by the ground-state
covariance so every unit direction m has the same disturbance; theta = 0.02.
Then dE = theta^2 m^T M m and dI_p(t) = theta^2 m^T Q_p(t) m (+ O(theta^4)) for every qubit pair p and recorded
time t in {0.5, 1.0, ..., N/4}. Q from 10 kicks (4 axes + 6 pair sums); M analytic (cross-checked vs simulated dE);
12 random directions test the quadratic prediction.
On equal-disturbance kicks (unit sphere in m), only the traceless part of each form varies; the isotropic part
is 'response to disturbance alone'.
Readouts:
  eta_E   = sum_p <Q~_p, M^>^2 / sum_p |Q~_p|^2  (traceless parts; 9-dim space; chance expectation 1/9)
            = pooled R^2 of response on energy across equal-disturbance kicks.
  pct_E   = percentile of eta_E among 4000 random unit traceless directions; p_E = 1 - pct_E.
  placebo = eta for the second-order forms of <X0>, <X1>, <X0 X1>, <Y0 Y1> (not energy).
  iso     = fraction of response norm in the isotropic part.
  nonlin  = median relative error of the quadratic prediction on the 12 random directions (validity: < 0.1).
Modes:
  one-way    : alpha = 0 (fixed Hamiltonian).
  write-back : couplings follow the geometry, J_b(t) = J [1 + alpha (I_b(t) - I_b^GS) / I_b^GS], I_b = MI of bond b,
               updated every dt = 0.05; alpha in {-0.5, -0.25, +0.25, +0.5}.
  control    : same, but J_b driven by I of a randomly permuted bond (3 fixed derangements), alpha = +/-0.5.
Sizes N = 10, 12, 14, 16 (18 if runtime allows, reported separately).
## Decision rules
  Energy coupling (one-way): p_E < 0.05 at every N AND eta_E above every placebo at every N.
  Mode effect: |eta_E(alpha) - eta_E(0)| larger than the spread (max - min) over the 3 controls at the same alpha,
               AND |eta_E(alpha=+/-0.5) - eta_E(0)| increasing monotonically with N.
  Validity: Stage A passes; nonlin < 0.1.
Limits stated in advance: this is a free-fermion-solvable model (integrable); kicks are perturbative; the
first-order X-kick response is reported but cannot be energy-tracking by construction (dE is second order).
