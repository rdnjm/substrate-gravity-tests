# Pre-registration: bookkeeping checks and local-profile decomposition of the long-range first-law excess
Written before any of the quantities below were computed. Model as in src/free_fermion_first_law.py; N = 1024
(confirmation run: N = 1024 vs 2048 agree to 4–12 % for the excess); lambda in {0, 0.5}; alpha in {3.25, 3.5, 3.75}.

## Method change (validated before use)
First-order responses dGamma/d eps from one diagonalisation (Daleckii–Krein: dGamma = V [F o (V^dag dM V)] V^dag,
F_mn = (s_m - s_n)/(w_m - w_n)), and S' = -(1/2) tr[arctanh(i Gamma_A) i dGamma_A]. Validation: must reproduce the saved
Richardson results (results/nonlocality_scan.csv, N = 1024, bump width 2 at the centre) for S' and K'_geo to 1e-5
relative before anything else is interpreted.

## Check A/B: bump rule x placement rule (bump width 2 at interval centre; l = 16 ... 128)
Bump rules (how each Hamiltonian term is scaled by 1 + eps * s_t):
  mid   s_t = g(bond midpoint)                       (used so far)
  end   s_t = [g(i) + g(j)] / 2
  smear s_t = average of g along the bond
  crit  bonds as 'end'; on-site h_i shifted so the local balance h_i = (1/2) sum_r (J_{i,r} + J_{i-r,r}) holds exactly
        (no local detuning by construction)
Placement rules for K'_geo:
  P_mid   beta(midpoint), only bonds with both ends in A (operators of A)          (used so far)
  P_split [beta~(i) + beta~(j)] / 2, beta~ = beta on A, 0 outside (includes half of edge-crossing bonds)
  P_smear (1/r) * integral of beta~ along the bond (fraction inside, weighted by beta)
Reference: mid/P_mid. Matched pairs: mid/P_mid, end/P_split, smear/P_smear, crit/P_split.
Fragility F = max over the other 11 combinations of |e/e_ref - 1| at l in {32, 64, 128}, per alpha; exponent p over l = 32–128.
  Robust:     F <= 0.3 for matched pairs and crit/P_split, and |p - p_ref| <= 0.2.
  Accounting: any matched pair or crit/P_split has F > 0.5 or flips the sign of e.
  Partly:     otherwise. Unmatched combinations are reported but not decisive.

## Decomposition: best local profile (user's least-squares proposal)
Interval l in {16, 32, 64} centred at N/2. Bumps: 'mid' rule, Gaussian widths {1.0, 1.5, 2.5}, centres every 0.5 site from
a - l/4 to b + l/4. Unknowns: beta(x) at every term position inside A (integers and half-integers), with placement P_mid
(and, as a second ansatz, P_split restricted to A's operators, i.e. site positions only).
Fit S'_m = sum_x beta(x) D_m(x) by least squares (velocity absorbed into beta).
Metrics (relative 2-norm over bumps): R_BW (Bisognano–Wichmann, no fit), R_in (in-sample), R_CV (fit on two widths,
predict the third; mean over the three choices).
Decision per alpha (lambda = 0.5) at each l:
  Local reweighting: R_CV <= max(2 R_CV(lambda = 0), 0.1 R_BW).
  Non-local:         R_CV >= 0.5 R_BW.
  Mixed:             otherwise.
Limitation stated now: a successful local fit shows a local profile suffices for Hamiltonian-bump perturbations; it does
not prove the exact modular Hamiltonian is local.
