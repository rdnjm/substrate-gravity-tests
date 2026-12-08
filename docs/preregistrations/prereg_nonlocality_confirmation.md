# Pre-registration: confirmation of the long-range first-law excess, p = alpha - 2 (option 2 follow-up)
Written 23 October 2026 before any new first-law data. Trigger: post hoc finding in reports/nonlocality_scan_note.md
(alpha = 3.5, lambda = 0.5: excess slope 1.34 at N = 1024, 1.46 at N = 2048; N-converged to ~6 % for l <= 64).

## Literature check (done first)
Long-range Kitaev chains are well studied (Vodola et al., PRL 113, 156402 (2014); Vodola, Lepori, Ercolessi, Pupillo,
NJP 18, 015001 (2016); Solfanelli et al., JHEP 2023, 66). For alpha > 2 the critical dispersion is linear (z = 1) with a
subleading non-analytic k^(alpha-1) term; the present model (Majorana couplings a_{2i+1} a_{2(i+r)}) is the equal
long-range hopping-and-pairing case. No paper was found (two searches) that reports how the Bisognano–Wichmann
first-law residual scales with alpha. If confirmed, the result is a measurement consistent with known dispersion physics,
not a new mechanism.

## Readout (corrected relative to the original scan)
Signed residual r = (S' - K'_geo) / K'_geo; excess e(l) = r(lambda, alpha) - r(lambda = 0) at the same N and l.
Exponent p = minus the log-log slope of |e| over l in {32, 48, 64, 96, 128}. Model, bump, derivatives as before
(src/free_fermion_first_law.py; Gaussian bump width 2 centred in the interval; Richardson eps = 2e-3, 4e-3).

## Runs
N = 2048: lambda in {0.25, 0.5} x alpha in {3.25, 3.5, 3.75}.   N = 1024: lambda = 0.5, alpha in {3.25, 3.75}.
Existing and reused: lambda = 0 at N = 1024 and 2048; (1024 and 2048, 0.5, 3.5).
Independence: alpha = 3.25 and 3.75 and every lambda = 0.25 run at N = 2048 are new (out of sample). (2048, 0.5, 3.5)
is a rerun of the data that generated the hypothesis and counts only as a reproducibility check.

## Pilot (structural): dispersion window exponent over k = pi/128 ... pi/16
1.17 / 1.37 / 1.55 for alpha = 3.25 / 3.5 / 3.75 (same at N = 1024 and 2048), i.e. 0.08–0.20 below alpha - 2 in this
window. The excess is therefore expected somewhat below alpha - 2.

## Decision rules (all at N = 2048 unless stated)
C1 exponent: for alpha = 3.25 and 3.75 (lambda = 0.5), |p - (alpha - 2)| <= 0.25.
C2 ordering: p(3.25) < p(3.5) < p(3.75) at lambda = 0.5.
C3 linearity in lambda: e(0.5) / e(0.25) within 2 +/- 0.3 at l = 32 and l = 64, every alpha.
C4 convergence: |e(N = 2048) / e(N = 1024) - 1| <= 0.15 for l in {16, 32, 64}, alpha = 3.25 and 3.75, lambda = 0.5.
C5 sign: e < 0 for every l >= 16, every alpha and lambda (observed at alpha = 3.5; checked out of sample).
Confirmed: C1–C4 all pass. Partially confirmed: C2 and C3 pass with C1 or C4 failing at one alpha. Not confirmed otherwise.
Secondary (reported, not decisive): |p - p_disp| using the pilot window exponents; p at lambda = 0.25.
