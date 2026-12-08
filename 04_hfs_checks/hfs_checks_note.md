# HFS operator-growth checks: probe position, raw Lanczos coefficients, size dependence

Pre-registration: `prereg_hfs_probe_size_checks.md` (written and saved before any new α was computed; one correction
made before running: the dip comparison is Welch/unpaired because diag0 and diag1 use different disorder streams).
Code: `hfs_probe_size.py` (runs; raw output in `out/*.json`) and `hfs_summarise.py` (JSON → CSVs in this folder). The
run script imports the original estimator from `Hologram-First-Substrate/codex` unchanged (`build_graph_hamiltonian`,
`lanczos_coefficients`, `window_robust_summary`, `topology_edges`, `mixed_ladder_edges`). Copies of the ten modules it
needs are in `codex_vendored/`, with checksums in `codex_vendored/PROVENANCE.md`. Figure: `../figures/hfs_checks.png`.
Reproduction check (7 Nov 2026): `hfs_summarise.py` rebuilds all four CSVs from `out/*.json` exactly. Re-running
`job_probe` for seed 0 of all four graphs (40 probe sites) through the vendored modules reproduces the saved b_n and
α bit for bit on that machine. The other modes (size, size12, precision, ladder_inf) were not rerun. [Review of
3 Dec 2026: on another machine no probe row was bit-identical; α agrees to ≤ 5×10⁻⁶ and b_n with n > ~17 are
rounding noise that differs across BLAS builds. The size12 chain row is not converged; see S2.]

## C0 Reproduction gate: passed exactly

Probe Z_0, 30 seeds, original code and seed streams: chain10 0.4016, ladder2x5 0.7357, diag0 0.7328, diag1 0.6219,
identical to the record at four decimals.

## P Probe position

The record's probe Z_0 sits on site 0, which is an end of the chain, a corner of the ladder, and one endpoint of the
single added diagonal (0, 6).

| probe | chain10 | ladder2x5 | diag0 | diag1 | separation | ratio | P1 | dip Δ (z) |
|---|---|---|---|---|---|---|---|---|
| site 0 (record) | 0.402 | 0.736 | 0.733 | 0.622 | 0.334 | 1.83 | robust | −0.111 (−17.9) |
| middle (4,5 / 2,7) | 0.453 | 0.748 | 0.746 | 0.827 | 0.295 | 1.65 | outside band | +0.082 (+17.6) |
| average over 10 sites | 0.418 | 0.732 | 0.728 | 0.738 | 0.314 | 1.75 | outside band | +0.011 (+3.3) |

**P1, pre-registered verdict: "probe-dependent".** The separation is ≥ 0.25 for every probe, and the falsifier
(< 0.10) is far from triggered. But the predicted ratio band 1.8–2.1 fails for the middle (1.65) and site-averaged
(1.75) probes. Per site (same index, `hfs_probe_site_alpha.csv`) the ratio is 1.83, 1.90, 1.83, 1.62, 1.63, 1.63,
1.62, 1.82, 1.89, 1.84 for sites 0–9: in band at 6 of 10 sites (within ~2 sites of the chain ends), out of band for the
central sites 3–6. (The per-row label "robust" that `hfs_summarise.py` gives site 0 is a per-row application of the
P1 rule; the pre-registered verdict is the single one above.)

**P2, pre-registered verdict: "probe-local".** Site-resolved Δ = α(diag1) − α(diag0):
−0.111, −0.023, +0.070, +0.024, +0.004, −0.045, −0.035, +0.093, +0.100, +0.032 for sites 0–9 (z = −17.9 … +18.2).
The drop occurs only at and next to the two endpoints of the added bond (sites 0, 1, 5, 6). Averaged over sites, the
diagonal *raises* α (+0.011, z = 3.3). For the middle and site-averaged probes α(diag1) ≥ α(ladder2x5), so the
proposal's structure falsifier would be triggered if the experiment did not probe site 0.

## B Raw coefficients: what the dip is

- b_1 = 1.8 = 2 h_x for every graph and site.
- b_2 = 2√(h_i² + deg_i) tracks the number of bonds at the probe site and the local field: 2.43 (one bond, chain end),
  3.13–3.22 (two bonds), 3.73–3.83 (three bonds) and 4.24 (four bonds, diag1 site 6), seed means over all sites.
- Adding the diagonal at the probe raises the early coefficients (b_6: 6.07 → 8.33) more than the late ones
  (b_20: 16.58 → 17.04).
- A straight line with free intercept fitted over n = 3–20 therefore gets a smaller slope. The "dip" is a
  local-coordination effect on the shape of the b_n curve at small n, not slower operator growth: b_20 is larger with
  the diagonal.
- Edge probes show odd/even staggering (negative increments at n = 9, 15 for the ladder corner; n = 11 for the chain
  end, n = 7, 10, 15 for diag1 at site 0). Middle probes show none. Not reported originally (prereg asks for n = 1–24):
  negative increments at n = 21–24 (chain end 21; ladder corner 21; diag0 site 0 at 9, 15, 21, 24; diag1 site 0 at
  21, 22), which lie in the energy-basis noise region; the "where b_n stops rising" point was not determined.

## S Size dependence and the "classically impossible beyond ~40 qubits" claim

**S1 (light cone).** Exact Pauli-string coefficients, common disorder on shared sites, chain probed at its end:
- N = 10 equals the 40-site chain to 1e-8 for all n ≤ 24.
- N = 8 equals it up to n = 18 (|Δb_20| = 1.9e-7).

The pre-registered prediction (agreement only up to n ≈ N − 1) was wrong. In this Hamiltonian the hard operator front
for a Z probe advances exactly one site per two Lanczos steps. Deviation (logged 3 Dec 2026): the pre-registration
compares N with N + 2 for N = 8, 10, 12; this check compared N = 8, 10 with N = 40 instead. The code for this
shared-disorder comparison is not committed (the review of 3 Dec 2026 reproduced it independently).

**S2 (α vs N), probe Z_0.**

| N | chain | ladder |
|---|---|---|
| 6 | 0.407 ± 0.005 | 0.637 ± 0.007 |
| 8 | 0.401 ± 0.005 | 0.709 ± 0.005 |
| 10 | 0.402 ± 0.004 | 0.736 ± 0.005 |
| 12 (10 seeds) | 0.387 ± 0.009 (exact Pauli strings; energy-basis value 0.390 superseded) | 0.737 ± 0.009 (energy basis; exact Pauli strings 0.7365 ± 0.0093, identical per seed to 2×10⁻⁷, 4 Dec 2026) |
| 40 (exact, Pauli strings) | 0.394 ± 0.005 (30 seeds) | 0.727 ± 0.012 (6 seeds) |

N = 10 vs 12: chain +0.015 (1.5 combined SE), ladder −0.001. Not finite-size quantities by the pre-registered rule.
**Correction (3 Dec 2026).** The committed N = 12 chain row (0.3904 ± 0.0087, `size_rows_12.json`,
`hfs_size_alpha.csv`) came from the memory-light energy-basis 3-term recursion, whose b_n depart from exact
Pauli-string b_n by up to 1.8×10⁻³ at n = 17, 0.43 at n = 19 and 4.3 at n = 20, inside the fit window. Every seed's α
was biased upward (+0.0001 to +0.0106) and seed 3 had 8 valid windows instead of 13 (seed 5: 18 instead of 23).
Recomputed with exact Pauli-string Lanczos (`hfs_pauli_exact.py size12 chain`; `out/size_rows_12_pauli_chain.json`;
`hfs_size_alpha_pauli.csv`): 0.3865 ± 0.0089. The verdict is unchanged (1.5 SE < 3 SE). The committed figure
`hfs_checks.png` (panel c) showed the superseded 0.390 point and had no committed plotting code (redrawn 4 Dec 2026, below). The ladder
N = 12 row was checked against exact Pauli-string Lanczos on 4 Dec 2026 (`hfs_pauli_exact.py size12 ladder`, run per
seed; `out/size_rows_12_pauli_ladder.json`): every seed agrees to 2×10⁻⁷ (mean 0.7365 ± 0.0093; 23 valid windows for
every seed; 4–5 min per seed). Unlike the chain, the ladder row was not biased by the 3-term recursion. N = 10 vs 12:
+0.0007 (0.1 combined SE). The figure `hfs_checks.png` was redrawn on 4 Dec 2026 from the committed tables
(`make_hfs_figure.py`). **Scope:** S2 and S3 use
probe Z₀ only. Size convergence is shown for Z₀; for a middle probe it is untested here (the review's 4-seed chain
check moved α by ≤ 4×10⁻⁴, provisional; the ladder middle probe is untested).

**S3 (feasibility).** Exact b_1…b_24 for a 40-site chain take about 13 s per seed on a laptop (now committed:
`hfs_pauli_exact.py chain40` → `out/inf_chain40.json`; rerun 3 Dec 2026: α = 0.3942 ± 0.0046 over 30 seeds, 9–18 s per
seed, 45,415 Pauli strings at n = 24 for every seed). Exact b_1…b_20 for a 2×20 ladder (40 qubits) take about
9 minutes per seed in pure Python, with 2.4 million strings at n = 20. Seed-mean b_n agree between 2×5 and 2×20 to
within 0.091 at n = 5, 10, 15, 20 (maximum over n ≤ 20: 0.19 at n = 13; different disorder samples, 30 vs 6 seeds).

**Consequence.** The coefficients that define α (n ≤ 20) depend only on the region the operator reaches in 20 steps.
For these graph motifs they are already converged at N = 10 and are computable exactly at N = 40 on a laptop. A
Stage 2 measurement on the same motifs at > 40 qubits would therefore not enter a regime classical computation cannot
reach. The record's statement that beyond roughly 40 qubits "no classical method can compute chaotic operator growth"
does not hold for this observable and window.

## Incidental finding: precision floor of the energy-basis Lanczos

The original dense estimator works in the energy eigenbasis. Its b_n depart from two independent exact methods
(dense in the computational basis; Pauli strings), which agree with each other to ≤ 3e-7 through n = 24 (the
Pauli-vs-dense comparison code is not committed; reproduced independently in the review of 3 Dec 2026):
- 1.5e-6 at n = 17, 9.4e-4 at n = 20, 1.9 at n = 24 (chain10, seed 0, second-worst of the 80 committed rows; the worst,
  chain10 seed 3, has 6.8e-3 at n = 20; the medians are 6e-8 / 1.8e-6 / 1.9e-5). These magnitudes are machine-specific
  (a rerun elsewhere gave 1.7e-7 / 1.1e-4 / 0.24 for the same case).
- Likely cause: rounding noise in high-frequency matrix elements, amplified by Lⁿ.
- Effect on α within the record's windows: ≤ 4e-5 (80 seed/site checks; identical valid-window counts).

The record's numbers (N ≤ 10, full re-orthogonalisation) are unaffected; this ≤ 4e-5 statement does not cover the
N = 12 size-check path (3-term recursion), which was affected (S2 correction). Anyone extending the window past
n ≈ 17 should not use the energy-basis method.

## Assessment

What survives, as a statement about an ordinary spin Hamiltonian: chain-like graphs grow operators more slowly than
ladders. The separation is ≥ 0.25 for every probe position, and for the end-site probe Z₀ it is converged in system
size (the size check used Z₀ only).

What does not survive in the form the proposal states it:
1. The ratio band 1.8–2.1 holds within ~2 sites of the chain ends (6 of 10 probe sites) and fails for central and
   site-averaged probes.
2. The ladder-plus-diagonal "dip" is a property of probing at the diagonal's endpoint. It reverses for most other
   probe sites and on the site average, and comes from the early-b_n shape plus a free-intercept linear fit.
3. The Stage 2 premise. These quantities are classically computable at, and well beyond, 40 qubits.

## Limitations

- Not tested: normalising α by a local energy scale to check whether the separation is a coordination effect (open
  item from the 17–23 Oct review).
- Panel a title of `hfs_checks.png` ("Dip only at the diagonal's ends") is too narrow: Δ < 0 also at sites 1 and 5;
  the text above ("at and next to") is correct. Panel b plots b_n up to n = 24, including the energy-basis noise region.

- One Hamiltonian parameter set; 30 seeds (10 at N = 12, 6 for the 40-qubit ladder).
- Only the record's window family and linear fit were used. A fit that models the early-n curvature might give a
  different α ordering for the diagonal graph; this was not tested.
- Feasibility was shown for quasi-1D motifs and n ≤ 20–24. Genuinely 2D graphs or windows to much larger n grow
  faster in string count and were not tested.
