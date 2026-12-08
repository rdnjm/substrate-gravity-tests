# Bookkeeping checks and local-profile decomposition of the long-range first-law excess

Pre-registration: `docs/preregistrations/prereg_bookkeeping_decomposition.md` (written before any quantity below was computed).
Code: `src/first_law_response.py`, `scripts/bookkeeping_checks.py`, `scripts/decomposition_bumps.py`,
`scripts/decomposition_fit.py`. Data: `results/bookkeeping_*.csv`, `results/decomposition_*.csv`.
Figure: `figures/decomposition.png`.

## Question

The confirmed signal from the non-locality scan is a small, signed excess in the geometric first law,
e = (S′ − K′_BW)/K′_BW − (same quantity at λ = 0), of order 10⁻³ at ℓ = 64, scaling as ℓ^−(α−2).
The prism test ruled out a scalar velocity shift. What remains open is whether the excess is
(i) an artefact of how energy is assigned to positions (bookkeeping), (ii) a local reweighting of the
Bisognano–Wichmann (BW) profile β(x), or (iii) something no local profile can represent.

## Model and method

Majorana ring, N = 1024, nearest-neighbour coupling 1 plus λ r^−α for r ≥ 2, critical h = Σ J_r, v = 2 Σ r J_r;
λ ∈ {0, 0.5}, α ∈ {3.25, 3.5, 3.75}. First-order responses come from a single diagonalisation
(Daleckii–Krein: dΓ = V[F∘(V†dM V)]V†, F_mn = (s_m − s_n)/(w_m − w_n)), with S′ = −½ tr[arctanh(iΓ_A) i dΓ_A].
Validated against the saved Richardson finite differences (`results/nonlocality_scan.csv`) to ≤ 6×10⁻⁷ relative,
below the pre-registered tolerance of 10⁻⁵. Each stored many-bump response was re-checked against a direct
calculation (max difference 7×10⁻¹⁵).

## Part 1 — bookkeeping checks (pre-registered)

Bump rules: how each Hamiltonian term is scaled by 1 + ε s_t (mid: g at bond midpoint; end: mean of g at the two
ends; smear: mean of g along the bond; crit: ends, with h_i re-balanced so the bump does not detune criticality).
Placement rules for K′: P_mid (β at midpoint, bonds inside A only), P_split (mean of β̃ at the two ends, β̃ = 0
outside A), P_smear (β̃ averaged along the bond). Bump width 2 at the interval centre, ℓ = 16 … 128.

**Your check 2 (does the bump scale long-range bonds by 1 + ε f?).** Yes. Every term, including each long-range
bond, is multiplied by 1 + ε g(midpoint). But a midpoint rule detunes the critical balance h_i = ½ Σ_r (J_{i,r} + J_{i−r,r})
locally. Local detuning, max_i |m_i|/h per unit ε:

| bump rule | λ = 0 | α = 3.25 | α = 3.5 | α = 3.75 |
|---|---|---|---|---|
| mid | 0.028 | 0.041 | 0.037 | 0.035 |
| end | 0.054 | 0.068 | 0.065 | 0.062 |
| smear | 0.037 | 0.050 | 0.046 | 0.044 |
| crit | 0 | 0 | 0 | 0 |

**Pre-registered verdict: "accounting" for all three α.** Each matched pair (end/P_split, smear/P_smear, crit/P_split)
shifts the excess by F = 0.9–9.8 relative to the reference over ℓ = 32–128, and all but one (end/P_split at α = 3.75)
flip its sign:

| α | end/P_split F (sign kept) | smear/P_smear F | crit/P_split F | p_ref (mid/P_mid) |
|---|---|---|---|---|
| 3.25 | 3.39 (no) | 2.79 (no) | 9.82 (no) | 0.95 |
| 3.5 | 1.85 (no) | 1.79 (no) | 6.69 (no) | 1.34 |
| 3.75 | 0.91 (yes) | 1.37 (no) | 5.78 (no) | 1.64 |

(p_ref is the N = 1024 exponent over ℓ = 32–128; at N = 2048 the confirmation run gave 1.14/1.46/1.74.)

Exploratory (post hoc):
- Under P_split, bonds that cross the entangling edge carry 0.02–0.69 % of K′ (ℓ = 32–128). That is comparable to or
  larger than the excess itself (0.012–0.23 %). Such bonds are not operators of A, so they cannot belong to K_A.
  Including half of them is the main reason the P_split/P_smear placements flip the sign.
- Restricting placements to operators of A still moves the excess: split_in by F = 0.57–3.4 (sign flips at
  α = 3.25 and 3.5; crit/split_in also flips at α = 3.75, `bookkeeping_exploratory.csv`), smear_in by F = 0.18–1.5.
- Changing only the bump rule while keeping P_mid: end 7–22 %, smear 2–7 %, crit 13–58 %. Removing the local detuning
  (crit) changes the α = 3.25 exponent from 0.95 to 0.43.

Reading: the excess (~10⁻³ of K′) is the same size as the ambiguity in where bond energy sits. These checks alone
cannot separate bookkeeping from physics. The least-squares fit in Part 2 was pre-registered for that purpose.

## Part 2 — least-squares local profile (pre-registered)

For each interval ℓ ∈ {16, 32, 64} centred at N/2, bumps of width σ ∈ {1.0, 1.5, 2.5} were placed every half site from
a − ℓ/4 to b + ℓ/4 (147 / 291 / 579 bumps). The fit is S′_m = Σ_x β_fit(x) D_m(x), where D_m(x) is the response
⟨δe(x)⟩ of all A-terms at position x. There is one unknown per term position (P_mid ansatz: 2ℓ − 1 unknowns) or per
site (site ansatz: ℓ unknowns, bonds split between their end sites). Metrics are relative 2-norms over bumps:
R_BW (BW profile, no fit), R_CV (fit on two widths, predict the third, averaged over the three choices).
Rule: local reweighting if R_CV ≤ max(2 R_CV(λ = 0), 0.1 R_BW); non-local if R_CV ≥ 0.5 R_BW; mixed otherwise.

| α | ℓ | R_BW | R_CV (P_mid) | verdict (P_mid) | R_CV (site) | verdict (site) |
|---|---|---|---|---|---|---|
| 3.25 | 16 | 0.042 | 6.8e-5 | local reweighting | 6.0e-3 | mixed |
| 3.25 | 32 | 0.041 | 1.3e-3 | local reweighting | 7.4e-3 | mixed |
| 3.25 | 64 | 0.041 | 0.044 | **non-local** | 6.1e-3 | mixed |
| 3.5 | 16 | 0.030 | 4.4e-5 | local reweighting | 3.9e-3 | mixed |
| 3.5 | 32 | 0.030 | 7.9e-4 | local reweighting | 4.7e-3 | mixed |
| 3.5 | 64 | 0.030 | 0.035 | **non-local** | 3.9e-3 | mixed |
| 3.75 | 16 | 0.023 | 4.5e-5 | local reweighting | 2.6e-3 | mixed |
| 3.75 | 32 | 0.022 | 4.9e-4 | local reweighting | 3.0e-3 | mixed |
| 3.75 | 64 | 0.022 | 0.032 | **non-local** | 2.5e-3 | mixed |

λ = 0 reference: R_BW = 9.6e-5 / 2.4e-5 / 5.6e-6 and R_CV(P_mid) = 9.8e-6 / 6.3e-5 / 1.7e-5 for ℓ = 16 / 32 / 64.

**Pre-registered verdict as worded:** local reweighting at ℓ = 16 and 32, non-local at ℓ = 64 (primary P_mid ansatz),
mixed throughout for the site ansatz.

### Post hoc diagnosis of the ℓ = 64 result

The ℓ = 64 "non-local" verdict is a property of the cross-validation split, not of the response:

| held-out width | α = 3.25 | α = 3.5 | α = 3.75 | λ = 0 | training-set singular-value ratio |
|---|---|---|---|---|---|
| 1.0 | 0.133 | 0.104 | 0.096 | 5.0e-5 | 4–9 × 10¹² |
| 1.5 | 2.5e-6 | 2.1e-6 | 2.1e-6 | 1.5e-9 | 5–7 × 10⁵ |
| 2.5 | 1.6e-6 | 1.3e-6 | 1.8e-6 | 1.2e-9 | 6–8 × 10⁵ |

Bumps of width 1.5 and 2.5 cannot resolve 127 unknowns at half-site spacing: the training matrix is numerically
singular, and its unconstrained null-space components make the prediction for width 1.0 fail. The λ = 0 reference
shows the same pattern (5×10⁻⁵ against 10⁻⁹). When the held-out width lies inside the training range, the local
profile predicts it to ~2×10⁻⁶, about 10⁴ times below R_BW.

### Where BW fails, and what the fitted profile looks like (post hoc)

- 93–96 % of the squared BW residual comes from bumps centred outside A or within 3 sites of an edge. Interior bumps
  carry 4–6 % (`results/decomposition_residual_zones.csv`; Fig. a).
- Site-ansatz profile at ℓ = 64 (Fig. b): β_fit/β_BW = 1.19 / 1.14 / 1.11 (1.194 / 1.145 / 1.111) at the outermost site (α = 3.25 / 3.5 / 3.75),
  the same at ℓ = 32. At the centre it is 1.0052 / 1.0024 / 1.0012, down from 1.0117 / 1.0060 / 1.0033 at ℓ = 32.
  For λ = 0 the edge value is 1.002.
- The bump the excess was found and confirmed with (width 2, centred) is not in the training set. The fitted P_mid
  profile predicts it with |S′/K′ − 1| ≤ 4.3×10⁻⁷, against a BW excess of 3.4×10⁻⁴ to 5.9×10⁻³: an 800–35,000× reduction
  (800 at α = 3.75, ℓ = 64; Fig. c, `results/decomposition_heldout_width2.csv`). This held-out analysis is post hoc. The better-conditioned but coarser site ansatz
  removes 67–96 % of it, less at larger ℓ (90–96 % at ℓ = 16, 67–71 % at ℓ = 64).

## Conclusion

[Review note, 3 Dec 2026: an independent power test found that this fit absorbs a deliberately non-local kernel
(3 % of ‖S′‖, Majorana pairs ≥ ℓ/4 apart) as well as the real data: R_CV 4.8×10⁻⁵ / 9.0×10⁻⁴ / 3.4×10⁻² at
ℓ = 16 / 32 / 64 against 4.4×10⁻⁵ / 7.9×10⁻⁴ / 3.5×10⁻² for the data, and a pure BW response plus 3 % non-local
kernel gives R_CV = 2.0×10⁻⁴, inside the pre-registered "local reweighting" band. One (λ, α) configuration; provisional.
The statements below therefore show that the excess is *consistent with* a local reweighting, not that it is one.
The edge rise itself is a genuine feature of the data. See README section 2.]

For Hamiltonian-bump perturbations, the confirmed long-range excess is reproduced by a local reweighting of the BW
profile. The reweighting is concentrated at the entangling edges: +11–19 % at the outermost site, independent of ℓ.
In the interior the site-ansatz profile rises by 0.1–1.2 %, falling with ℓ; the P_mid profile, which gives the
held-out result, oscillates by ±5 % between sublattices at ℓ = 64 (0.951 / 1.007). The pre-registered rule returns "non-local" only at
ℓ = 64, and the post hoc check above traces that to an ill-posed cross-validation split.

That a lattice entanglement Hamiltonian deviates from the BW form near the edges is expected. It has been studied
in detail for free-fermion chains (Eisler & Peschel, J. Phys. A 50, 284003 (2017), arXiv:1703.08126; Eisler, Tonni &
Peschel, J. Stat. Mech. (2019) 073101, arXiv:1902.04474) and for interacting lattice models (Giudici, Mendes-Santos,
Calabrese & Dalmonte, PRB 98, 134403 (2018), arXiv:1807.01322). What these runs add is narrow: in this long-range
Kitaev chain the edge correction grows as α decreases, which is the origin of the ℓ^−(α−2) excess.

The excess (the one positive lead from the non-locality scan) is therefore consistent with standard lattice physics,
but this test cannot exclude non-local contributions (review note above and Limitation 1). It is not evidence that
anything non-local enters the modular Hamiltonian; nor does it show that nothing does.

## Limitations

1. A local profile that fits Hamiltonian-bump responses is sufficient for those perturbations. It does not show
   that the exact K_A is local. The exact free-fermion kernel arctanh(iΓ_A) differs from the BW kernel element by
   element at O(1) per separation; those differences cancel when contracted with bump responses. The first law only
   probes K_A along the directions that bumps excite.
2. One system size (N = 1024), λ = 0.5 only, ℓ ≤ 64 for the fit. The N = 2048 confirmation covered the excess, not
   the fit.
3. The site ansatz is "mixed" even though it removes most of the excess. Even at λ = 0 it has an intrinsic error
   (R_CV 1.7–4.4×10⁻⁴), because a site-only weight cannot represent separate weights for on-site and bond terms.
4. The P_mid fit is ill-conditioned (condition numbers 10⁴–10⁶). Profile values at individual half-integer
   positions are not well determined; integrated quantities and out-of-sample predictions are.
5. The ℓ = 64 diagnosis (held-out width outside the training range) is post hoc. The pre-registered verdict stands
   as worded above.
