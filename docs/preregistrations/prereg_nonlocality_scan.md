# Pre-registration: non-locality scan of the geometric first-law residual (option 2)
Written 23 October 2026 before any first-law mismatch was computed for lambda != 0. A structural pilot was run first and
looked only at (i) the k -> 0 velocity, (ii) the central charge, (iii) the dispersion of the model; results below.

## Question
The lattice residual of the geometric (Bisognano–Wichmann) first law falls as 1/l^2 (validated: 4e-4 at l = 8, slope
-1.8 to -2.2, N-independent). How non-local must the microscopic couplings be for the residual to fall more slowly,
i.e. for a 'substrate correction' to stand out from the lattice baseline at large regions?

## Model (src/free_fermion_first_law.py)
Majorana ring, H = i sum_i h a_{2i} a_{2i+1} + i sum_i sum_{r=1}^{N/2-1} J_r a_{2i+1} a_{2(i+r)}, antiperiodic BC,
J_1 = 1, J_r = lambda r^(-alpha) for r >= 2, h = sum_r J_r (critical). lambda = 0 is the transverse-field Ising ring
(validated against exact diagonalisation). Velocity v = 2 sum_r r J_r. Metric bump: all couplings x (1 + eps g(x)),
Gaussian width 2 centred in the interval; Richardson-extrapolated derivatives (eps = 2e-3, 4e-3). Mismatch =
|S' - K'_geo| / |K'_geo|; K'_geo uses all terms with both sites inside the interval, weighted at their midpoint.

## Pilot (structural, not outcome)
- v formula agrees with the numerical k -> 0 slope (to 3e-4 at alpha = 3, 3e-3 at alpha = 2.5, exact at alpha = 5).
- Central charge from S(l) at N = 1024: 0.5000 (lambda = 0), 0.5000 (alpha = 3), 0.4998 (alpha = 2.5), 0.5000 (alpha = 5).
- Relative velocity correction |eps(k)/(v k) - 1| over k = pi/128 ... pi/16 scales as k^p_disp with
  p_disp = 0.60, 0.97, 1.37, 1.97, 2.00, 2.00 for alpha = 2.5, 3, 3.5, 5, 6, inf.

## Prediction (fixed now)
Leading irrelevant correction from the couplings: non-analytic dispersion term |k|^(alpha-1), giving a relative
correction (k a)^(alpha-2) for 2 < alpha < 4; for alpha > 4 the lattice k^2 term dominates. Hypothesis H: the
first-law residual scales like the relative velocity correction at k ~ pi/l, so
    mismatch ~ l^(-p),  p = min(alpha - 2, 2).

## Runs
N = 1024: lambda in {0.25, 0.5} x alpha in {2.5, 3.0, 3.5, 5.0, 6.0}, plus lambda = 0.
N = 2048: (lambda, alpha) = (0.5, 3.0) and lambda = 0 (size check).
l in {8, 12, 16, 24, 32, 48, 64, 96, 128}.

## Decision rules
R1 baseline: lambda = 0, log-log slope over l in {16 ... 64} within 2 +/- 0.3.
R2 fast decay: alpha = 5, 6 (both lambda): slope over l in {16 ... 64} within 2 +/- 0.3.
R3 slow decay: alpha = 2.5, 3.0, 3.5 at lambda = 0.5: slope over l in {32 ... 128} within (alpha - 2) +/- 0.3.
R4 linear in lambda: alpha = 2.5, 3.0, l = 128: (m(0.5) - m(0)) / (m(0.25) - m(0)) within 2 +/- 0.4.
R5 size: (0.5, 3.0) and lambda = 0: mismatch at N = 2048 within 20 % of N = 1024 for every l <= 128.
H is supported if R1–R3 pass; R4–R5 are consistency checks. Failures are reported as found; the prediction is not
adjusted after seeing data. Secondary (not decisive): two-term fit m = A l^-2 + B l^-p over all l.

## Interpretation fixed in advance
If H holds: a correction that falls more slowly than the lattice 1/l^2 requires couplings decaying slower than r^-4,
and its fall-off exponent is alpha - 2. In a relativistic continuum such couplings imply an energy-dependent velocity
(Lorentz violation) of relative size (k a)^(alpha-2); this links the toy question to existing bounds on
energy-dependent light speed. This is a 1+1-dimensional free-fermion statement; carrying it to 3+1-dimensional gravity
is an analogy, not a derivation.
