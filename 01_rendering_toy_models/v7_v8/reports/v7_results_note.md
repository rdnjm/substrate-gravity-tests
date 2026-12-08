# Substrate toy model v7: results note

Script: substrate_toy_model_v7.py (exact state vector, ring of N qubits, TFIM gate J=1.0, h=1.05, dt=0.4,
10 evolution steps, 3 response steps). Main run: N = 10-20 (even), 20 seeds, modes one-way / write-back (beta 0.2) /
random pairing (beta 0); post-kick dynamics follows each mode's own rule. Secondary run: brickwork after the kick
(v5/v6 convention), N = 10-18, 10 seeds; same conclusions.

## Verification
- Self-tests (machine precision): Bell-pair MI = 2 bits; product state MI = 0; local kicks leave MI unchanged;
  kick energy from the 4-site RDM equals the full-ring energy difference; no-kick response = 0 exactly;
  one-way response = 0 outside the 3-step light cone; random-mode branches see identical pairings.
- One-way trajectory reproduces v5 exactly (state overlap 1.000, geometry difference 1e-13).
  Write-back differs from v5 by design (v7 pairs on the fixed mapping, not on max(I)-normalised distances).

## Findings
1. The v5 locality statistic (corr ~ -0.5 to -0.75) is the same with and without the kick in every one of the
   360 main runs (panel a). It measures ordinary evolution and regression to the mean, not a kick response.
2. Kick calibration: +0.05 of *total* ring energy is out of reach by local rotations on qubits 0/1 in most
   one-way runs (those states sit near a local energy maximum). v7 uses +/-0.01. A few runs miss
   (one-way: 1-3 of 20 per N); these are excluded from the energy readouts.
3. Energy specificity r_E = (A_plus - A_zero)/(A_plus + A_zero), pooled over N (mean +/- SE over runs):
   one-way 0.097 +/- 0.026, write-back -0.020 +/- 0.024, random -0.010 +/- 0.023.
   Ratio A_zero/A_plus (seed-mean amplitudes, N = 10..20): one-way: 0.74, 0.87, 0.98, 0.76, 0.98, 0.76; random: 0.95, 0.83, 0.90, 1.24, 1.31, 0.97; write-back: 0.98, 0.83, 1.51, 0.95, 2.63, 0.53.
   One-way: the equal-size zero-energy kick gives 74-98 % of the +0.01 response. Write-back and random:
   the ratio scatters from about 0.5 to 2.6 with no consistent sign, i.e. the zero-energy kick is not
   systematically weaker. In no mode does the response track the injected energy beyond the small one-way residual.
4. The response is odd under plus -> minus (rOdd ~ 0.95-1.0), but the selected minus kick is the same rotation
   with the angle reversed, so this is linear-response symmetry, not evidence of energy coupling.
5. Write-back vs random pairing (paired by seed): no readout differs by > 2.6 SE at any N, and none grows with N.
   By the Phase-2 criterion of the research plan this is the failure outcome at beta = 0.2.
6. Write-back vs one-way differs strongly (stability z up to 20, energy per site 0.07 vs 0.55, locality in ring
   distance), but write-back = random, so these gaps come from non-local connectivity and heating towards
   infinite temperature, not from geometry feedback.
7. Exploratory beta scan (N = 10-16, 10 seeds, not pre-registered): beta <= 0.2 is indistinguishable from random;
   beta >= 1 freezes into fixed pairs (repeat rate 1.0, zero response). In between, write-back becomes more stable
   only as the pair-repeat rate rises, i.e. by partial freezing. At fixed beta the effect weakens with N because
   the partner weights are normalised over N-1 candidates.

## Limits
- Exact simulation to N = 20 only; kicks are small (linear-response regime).
- 'Energy' is meaningful only at kick time: non-local gates do not conserve the ring Hamiltonian.
- Distances are capped at 9.21 for MI below 2e-4 bits; up to 37 % of one-way pairs at N = 20 are capped.
- 'Gravity-like' has no defined sign or falloff here; the readouts test energy specificity and mode
  differences, not agreement with linearised GR.

## Run 1 (v7b): does the response track the injected energy?
Script: substrate_energy_response_v7b.py. N = 12-18, 20 seeds, 3 modes (240 states). Per state: 44 kicks on qubits
(0,1), all with infidelity 1.0e-3 (equal disturbance), spanning dE of about +/-0.012 to +/-0.017. Linear-response
matrix L (qubit pairs x 6 kick directions) from central differences; 30 random directions test linearity.
Validity rule (pre-registered: nonlinearity < 0.1) excluded 9/80 one-way, 7/80 write-back, 0/80 random states.
Two of the eight placebo observables (Z on qubits 2 and N-1) are trivially unaffected by a kick on (0,1) and
dropped out (zero gradient); six placebos remain.

Pooled over N (valid states, mean +/- SE):
| mode | percentile of energy direction (chance 0.5) | placebo median | eta_E (chance 1/6) | best single direction |
|---|---|---|---|---|
| one-way | 0.628 +/- 0.034 | 0.053 | 0.25 | 0.80 |
| write-back | 0.497 +/- 0.034 | 0.491 | 0.16 | 0.56 |
| random | 0.453 +/- 0.035 | 0.467 | 0.16 | 0.54 |

- One-way passes the pre-registered energy-coupling rule (pooled 3.8 SE above chance; > 2 SE at N = 12, 16, 18,
  not at N = 14), but weakly: the energy direction carries 25 % of the response, against 17 % by chance and 80 %
  for the best direction. The response is not a function of energy. The placebo median in one-way (0.05) lies far
  below chance, so in that mode the single-site placebos are not a neutral null; the random-direction null is the
  pre-registered one.
- Write-back and random: the energy direction is no more response-carrying than a random direction.
- Positive control (final total energy tracks initial dE): cos^2 = 0.75 one-way, 0.47 random, 0.39 write-back (valid states only). It is
  below 1 in one-way because 3 Trotter steps at dt = 0.4 conserve the ring energy only approximately.
- Mode effect (write-back - random, paired): -0.05 +/- 0.09, +0.09 +/- 0.12, +0.02 +/- 0.12, +0.22 +/- 0.07 at
  N = 12, 14, 16, 18. Only N = 18 exceeds 2 SE. Four sizes were tested, the sequence is not monotonic, and 3 of the
  20 write-back states at N = 18 were excluded by the linearity rule. Not met as pre-registered; a candidate that
  needs fresh seeds at N = 18 and a point at N = 20.

## Confirmation run (pre-registered in prereg_confirmation_run.md)
- Run A, N = 18, write-back vs random, fresh seeds 20-59: 35 valid pairs (5 write-back states excluded by the
  linearity rule, 0 random). Paired difference d = -0.038 +/- 0.057 (z = -0.66). pct_E: write-back 0.502,
  random 0.540; eta_E 0.159 vs 0.185.
- Decision: NOT CONFIRMED. The Run 1 N = 18 gap (+0.22 +/- 0.07, seeds 0-19) did not replicate and is treated as a
  statistical fluctuation. Secondary, all 60 seeds at N = 18: d = +0.046 +/- 0.048.
- Run B (N = 20) was stopped before completion: the decision rule required both runs to pass, so it could not
  change the outcome.
- Conclusion for this observable: with the pair-selection write-back rule (beta = 0.2), write-back and random pairing
  are indistinguishable in how strongly the geometry response follows the injected energy, up to N = 18.
  The pair-selection write-back rule is retired for this observable.

## Run 2: ground-state setting (v8; pre-registered in prereg_run2_groundstate.md)
Script: substrate_groundstate_v8.py. Ring, H = J sum Z Z + h sum X, J = 1, h = 1.05; exact ground state (Lanczos),
exact Krylov time evolution; geometry = two-site MI. Kicks: Z2-odd rotations (Y, Z on qubits 0, 1), equal
disturbance, theta = 0.02; response forms Q_p(t) recorded at t = 0.5 ... N/4 and compared with the energy form M.

### Stage A benchmarks (all pass)
- A1 ground-state energy vs free fermions: max |difference| = 4.3e-14 (N = 10-18).
- A2 central charge at h = J: c = 0.5029, 0.5024, 0.5021, 0.5018, 0.5016 for N = 10-18 (Ising CFT: 0.5;
  within 0.6 % at every N). At h = 1.05, c_eff = 0.487 -> 0.464, drifting down with N
  as expected slightly off criticality (xi ~ 20 sites).
- A3 light cone: front velocity 1.82, 1.96, 1.99, 1.96 for N = 12-18 vs v_max = 2 min(J,h) = 2
  (Calabrese-Essler-Fagotti, arXiv:1204.3911). DEVIATION: the pre-registered probe dI(0, r) contains the kicked
  site and responds at t = 0+ for all r (gave a meaningless velocity); replaced by the MI of bond (r, r+1).

### Structural result (from the pilot, confirmed)
A kick on the ground state changes the energy only at second order in the kick angle (first-order dE < 2e-13).
The Z2-even X kick changes the geometry at first order, so for that kick the geometry response cannot be a function
of the injected energy. The Z2-odd kicks change both at second order; those are tested below.

### Energy coupling, one-way (alpha = 0); chance share = 1/9 = 0.111
| N | eta_E (energy) | p_E | eta X0X1 | eta Y0Y1 | eta X0 | isotropic share |
|---|---|---|---|---|---|---|
| 10 | 0.234 | 0.0068 | 0.249 | 0.241 | 0.086 | 0.54 |
| 12 | 0.234 | 0.0058 | 0.252 | 0.227 | 0.083 | 0.57 |
| 14 | 0.229 | 0.0048 | 0.252 | 0.217 | 0.083 | 0.59 |
| 16 | 0.221 | 0.0072 | 0.252 | 0.206 | 0.081 | 0.61 |
| 18 | 0.213 | 0.0095 | 0.250 | 0.198 | 0.080 | 0.62 |
- Validity: quadratic-prediction error <= 7.2e-04; energy-form check <= 1.4e-04.
- p_E < 0.05 at every N, but the placebo <X0 X1> carries more of the response than energy at every N.
  Pre-registered energy-coupling rule: NOT MET. The geometry response aligns with local two-site correlation forms
  generally; the energy form is one of them and is not singled out. 54-62 % of the response is isotropic (identical
  for every equal-disturbance kick), and that share grows with N.

### Write-back (couplings follow bond MI) vs shuffled-bond controls
| N | dEta(+0.5) | wb - ctrl mean (+0.5) | ctrl spread (+0.5) | dEta(-0.5) | wb - ctrl mean (-0.5) | ctrl spread (-0.5) |
|---|---|---|---|---|---|---|
| 10 | +0.233 | +0.009 | 0.052 | -0.129 | -0.012 | 0.081 |
| 12 | +0.231 | +0.003 | 0.062 | -0.132 | -0.006 | 0.027 |
| 14 | +0.224 | -0.013 | 0.054 | -0.130 | -0.021 | 0.060 |
| 16 | +0.213 | +0.019 | 0.068 | -0.126 | -0.020 | 0.018 |
| 18 | +0.198 | +0.007 | 0.048 | -0.121 | +0.002 | 0.039 |
- Feedback changes the energy alignment strongly (+0.20 to +0.23 at alpha = +0.5; -0.12 to -0.13 at -0.5), but the
  shuffled-bond controls produce the same change: write-back minus control mean is within +/-0.02, inside the control
  spread, at every N. The shift does not grow with N (alpha = +0.5: 0.233 -> 0.198 from N = 10 to 18).
- Pre-registered mode rule: NOT MET. Note on the rule's wording: its first clause (shift larger than the control
  spread) is satisfied literally, but it compared against the controls' scatter rather than the controls' own
  shift, which is the intended comparison; the second clause (growth with N) fails regardless.
- Interpretation: feedback strength matters, the source of the feedback does not. Coupling modulation driven by
  any kick-induced MI change reshapes the response in the same way, so this is not evidence for geometry acting
  back on the substrate.

### Limits
Integrable (free-fermion) model; perturbative kicks; N <= 18 (N = 20 extension stopped unfinished after ~8 h; not part of the pre-registration); one kick location
(translation invariance); h = 1.05 is slightly off-critical; MI-based geometry only (no interval entropies).
