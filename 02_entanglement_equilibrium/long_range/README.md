# Long-range first-law follow-up runs

Free-fermion (Majorana) ring with couplings J_1 = 1, J_r = λ r^(−α) for r ≥ 2, at its critical point. The
geometric first law S′ = K′_geo is tested for Gaussian bumps inside and outside an interval of ℓ sites; K′_geo uses
the Bisognano–Wichmann profile with the k → 0 velocity. Paths below are relative to this folder. Pre-registrations
are in `../../docs/preregistrations/`.

| Step | Pre-registration | Script | Output (`results/`) | Note |
|---|---|---|---|---|
| Lattice first-law check (λ = 0, N = 400/800) | none (benchmark) | `scripts/run_first_law_check.py` | `check_first_law_richardson.csv` | figure `check_first_law.png` |
| Non-locality scan | `prereg_nonlocality_scan.md` | `scripts/nonlocality_scan.py` | `nonlocality_scan.csv` | `nonlocality_scan_note.md` |
| N = 2048 size check (exploratory, post hoc) | none | `scripts/nonlocality_size_check.py` | `nonlocality_size_check.csv` | `nonlocality_scan_note.md` |
| Confirmation runs (α = 3.25–3.75) | `prereg_nonlocality_confirmation.md` | `scripts/nonlocality_confirmation.py` | `nonlocality_confirmation.csv` | figure `nonlocality_confirmation.png` |
| Prism test | `prereg_prism_test.md` | `scripts/prism_test.py` (post-processing) | `prism_test.csv` | `prism_test_note.md` |
| Bookkeeping checks | `prereg_bookkeeping_decomposition.md` | `scripts/bookkeeping_checks.py` | `bookkeeping_checks.csv`, `bookkeeping_fragility.csv`, `bookkeeping_exploratory.csv` | `bookkeeping_decomposition_note.md` |
| Local-profile decomposition | `prereg_bookkeeping_decomposition.md` | `scripts/decomposition_bumps.py` → `scripts/decomposition_fit.py` | `decomposition_*.csv` | `bookkeeping_decomposition_note.md` |

Library: `src/free_fermion_first_law.py` (correlation matrix, entropies, Richardson-extrapolated S′ and K′_geo) and
`src/first_law_response.py` (bump-response matrices for the bookkeeping and decomposition steps).

Running: `python scripts/<name>.py` from any directory. Outputs go to `results/`, or to `$RESULTS_DIR` if that is set;
setting it lets a re-run be compared with the committed files without overwriting them. Exception: since 3 Dec 2026
`prism_test.py` writes to `results/rerun/` by default (or `$RESULTS_DIR`, or a path given as its argument), because
it previously overwrote the committed `results/prism_test.csv`. The Pool-based scripts fail where
`multiprocessing.Pool` cannot create pipes (some sandboxed Windows environments); their job functions can be run
serially or through a thread pool with unchanged numerics. `decomposition_bumps.py`
writes intermediate `decomp_bumps_*.npz` files (not committed; about 36 min with 4 workers at N = 1024) that
`decomposition_fit.py` reads. Requirements: numpy, scipy, pandas.

Not included: the plotting code for the five figures. They were drawn from the CSVs above.
`check_first_law_richardson.csv` has a duplicate: at N = 400, ℓ = 16 the "width ℓ/8" bump equals "width 2" and is
labelled "width 2", so the width-ℓ/8 series has no ℓ = 16 point.

## Reproduction checks (7 Nov 2026)

These were run in a different session and environment from the original runs.
- `prism_test.py`: reproduces `results/prism_test.csv` exactly (792 rows). (3 Dec 2026: rerun after the output-path
  change reproduces it to 1.3×10⁻¹¹.)
- `run_first_law_check.py` (full rerun, 218 s): dS identical for all rows in that environment (a rerun on another
  machine in the review of 3 Dec 2026 found outside-bump dS differing by up to 6×10⁻⁵ relative, so this is
  environment-specific); dK agrees to ≤ 1.5×10⁻⁸ relative for bumps inside the interval. The outside-bump rows at
  N = 800 are at the precision floor for every ℓ (absolute residual 3×10⁻¹¹ to 2×10⁻¹⁰), not only at large ℓ. Outside bumps differ by ≤ 3.8×10⁻¹⁰ in absolute terms, within 1.5× a round-off estimate
  (2.2×10⁻¹⁶ Σ|terms of K| / e). Because outside-bump dK can be as small as 1.2×10⁻⁷, the outside-row mismatches at
  large ℓ are precision-limited in both runs. The committed CSV is the original output of an earlier inline version
  of the same algorithm, which wrote 8 columns; the library now also writes lam, alpha and v.
- `nonlocality_scan.py`, configurations N = 1024 with λ = 0 and with λ = 0.5, α = 3.5 and 5 (single-threaded BLAS):
  - λ = 0.5, α = 3.5: dS to ≤ 2×10⁻⁸ and dK to ≤ 6×10⁻⁷ relative.
  - Lattice baseline (λ = 0): reproduces to ≤ 1.5×10⁻⁸ absolute for ℓ ≤ 48, but differs by 6 % and 9 % at ℓ = 96
    and 128 (2.17→2.30×10⁻⁶ and 1.20→1.30×10⁻⁶). This is the Richardson finite-difference precision floor, which
    shifts with the numerical-library build. Treat residuals of order 10⁻⁶ as uncertain at the 10 % level.
  - α = 5 excess: same to ≤ 0.5 % for ℓ ≤ 64 and 4–12 % at ℓ = 96–128. Fall-off exponents change by ≤ 0.03 in every
    fit window tried (16–48: 3.66; 16–64: 3.48; 24–64: 3.18; 32–96: 2.96→2.93).
  - None of the conclusions in the notes change. α = 6 was already marked as at the precision floor.
- Not rerun: `nonlocality_size_check.py` and `nonlocality_confirmation.py` (N = 2048), `bookkeeping_checks.py`, and
  `decomposition_bumps.py`/`decomposition_fit.py` (about 36 min plus the fit).
