# Pre-registration: HFS operator-growth checks (probe position, raw Lanczos coefficients, size dependence)

Written 2026-10-25, before any quantity below was computed. Only the code in
`Hologram-First-Substrate/codex` was read (to reuse the original estimator); no new α values were looked at.

## Model and estimator (unchanged from the record; original functions imported, not re-implemented)
H = −Σ_<ij> Z_i Z_j − 0.9 Σ X_i − Σ (0.7 + δ_i) Z_i, δ_i = 0.19·N(0,1) (`build_graph_hamiltonian`).
Infinite-temperature operator Lanczos in the energy basis with full re-orthogonalisation (`lanczos_coefficients`),
24 steps. α: straight-line fit b_n = α n + γ on 23 windows (start ∈ {2..6}, end ∈ {12..20}, width ≥ 8; slice
convention of `fit_window`), valid if R² ≥ 0.90 and 0.05 ≤ α ≤ 10; per-seed α = mean over valid windows
(record convention for the August exact values). Graphs: chain10 (open chain, `topology_edges('chain', 10)`),
ladder2x5 (`topology_edges('ladder', 10)`: legs 0–4 and 5–9, rungs i–(i+5)), ladder+1 diagonal
(`mixed_ladder_edges(5, d)`, diagonal (0, 6)). Disorder seeds: 20260514 + 1000 s + 23 len(topology) + N for
chain/ladder (August Phase C stream), 20260630 + 1000 s + 17 d for the diagonal series (Phase 12 stream); s = 0..29.

## C0 Reproduction gate (must pass, else stop and report)
Probe Z_0, 30 seeds: seed-mean α within 0.002 of the record: chain10 0.4016, ladder2x5 0.7357,
diag0 0.7328, diag1 0.6219.

## P Probe position
For each graph and every site i = 0..9, α(Z_i) on the same 30 seeds. Report: site-resolved means, the site average,
and the "middle" probe (chain: sites 4, 5; ladder/diag1: middle rung, sites 2, 7).
P1 (headline separation). The proposal's numbers are probe-robust if, for both the site average and the middle
probe, separation(ladder − chain) ≥ 0.25 and ratio within 1.8–2.1. Separation < 0.10 triggers the record's falsifier.
Otherwise: "probe-dependent".
P2 (dip). Δ = α(diag1) − α(diag0); the two graphs use different disorder streams (17·d in the seed), so SE is the
Welch (unpaired) combined seed-SE. Dip "global" if Δ < 0 with |Δ| ≥ 3 SE for the site average;
"probe-local" if Δ < 0 at probe 0 but |Δ| < 3 seed-SE or Δ > 0 for the site average; report the site-resolved Δ(i).

## B Raw coefficients
Plot b_n (seed mean ± seed SD), n = 1..24, for the three graphs, probe 0 and middle probe; overlay the window range.
Descriptive only; report any odd/even staggering (sign alternation of b_{n+1} − b_n) and where b_n stops rising.

## S Size dependence and the "classically impossible beyond ~40 qubits" claim
S1 (light cone, exact). Chain probed at site 0 with N = 8, 10, 12 sharing the same first-site disorder fields:
find the largest n for which b_n agrees to 1e-8 between N and N + 2. Prediction from the support argument:
agreement up to n ≈ N − 1 (radius-n support), not beyond.
S2 (α vs N). Seed-mean α (same window family) for chains N = 6, 8, 10, 12 and ladders 2×3, 2×4, 2×5, 2×6
(probe 0, 30 seeds; 10 seeds at N = 12 if runtime requires). Rule: α at N = 10 is a finite-size quantity if it
differs from N = 12 by more than 3 seed-SE (combined); state the drift either way.
S3 (feasibility). Count of Pauli strings in Lⁿ Z_0 for an untruncated infinite chain/ladder as a function of n,
as far as 8 GiB allows, to show at what n exact large-N b_n is classically reachable. Descriptive.

## Limitations stated now
N ≤ 12 by dense diagonalisation (8 GiB). These checks test the estimator and the claims about it; they do not test
anything about a substrate. Whatever survives is a property of an ordinary spin Hamiltonian.
