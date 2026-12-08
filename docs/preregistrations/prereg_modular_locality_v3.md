# Pre-registration: kernel-level locality test, version 3 (wider coupling and α range)

Written 4 Dec 2026, before any exact modular kernel was computed for the configurations below. Version 2
(`prereg_modular_locality.md`) and its results (λ = 0.5; α = 3.25, 3.5, 3.75; verdicts "local reweighting",
"local reweighting", "mixed" by 0.006–0.011; non-local range ≤ 2 sites) are known. Everything not stated here is
unchanged from v2: model, kernels, BKM metric, local subspace, observables K1–K4, gates G1–G8, decision thresholds
(φ ≤ 0.2 local; φ ≥ 0.5 non-local; otherwise mixed), range classes and the scaling rule.

## Question

Does the v2 verdict ("the long-range excess is a local reweighting of the energy density, with a short fixed-range
remainder") hold at other coupling strengths and exponents, or was λ = 0.5 special? And is the α = 3.75 "mixed"
verdict the edge of a trend in α?

## Grid (N = 1024; ℓ = 16, 32, 64; baseline λ = 0 recomputed with the same code)

- λ = 0.25 and λ = 1.0, each at α = 3.25, 3.5, 3.75 (6 configurations).
- λ = 0.5 at α = 3.0 and α = 3.9 (2 configurations).
- Not run (compute limit of this machine): N = 2048, ℓ = 128, the full probe set and the G3b finite-difference set
  beyond the centred bump. The probe-level scaling rule uses the centred bump only, as in v2's decisive version.

## Planted-signal check for the new configurations (before their real kernels)

For each of the 8 configurations at ℓ = 32, using v2's construction (W_true = W_BW(λ, α) + D_loc + η N_c, λ = 0
baseline in its own metric): 3 nulls (edge, interior, random profiles); N1 and N3 at ρ_N = 0.1 and 1, seed 0; the
reviewer N4 case, seed 0 (8 cases per configuration, 64 in all).
Criteria (all required before that configuration's real kernels are interpreted):
- recovery |φ − φ_true| ≤ 0.02 + 0.1 φ_true for at least 4 of the 5 non-null cases of each configuration;
- every null "local reweighting";
- the reviewer case "mixed" or "non-local".
A configuration that fails is reported as "not validated" and its verdicts are not interpreted.

## Secondary metric (reported, not decisive)

φ and μ in the Hilbert–Schmidt (Frobenius) inner product on kernels, for every real configuration. Expected,
from the v2 pilot, to be dominated by nearly pure entanglement modes (large |W| entries), which the BKM metric
down-weights; it is a robustness report, not a second test.

## Decision and reporting

Per configuration and ℓ: v2 verdict rules. Summary questions, answered in advance as:
- "λ-robust": the verdict at each α is the same at λ = 0.25, 0.5 and 1.0, for every ℓ.
- "α trend": φ at ℓ = 64 increases monotonically over α = 3.0, 3.25, 3.5, 3.75, 3.9 at λ = 0.5 (v2 values used
  for the middle three).
- Range: "fixed lattice range" in every validated configuration, or list the exceptions.
