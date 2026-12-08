# Phase 8 Krylov Candidate Robustness

## Purpose

This artifact stress-tests the first Krylov topology candidate.  The previous
artifact found:

```text
chain < ring < ladder
```

for the Krylov/Lanczos operator-growth slope `alpha` at `N=8`, using
`O_0 = Z_0`.

This file asks whether that result survives obvious falsifiers, or whether it
was only an artifact of the original operator, site, coupling normalization, or
system size.

## Pre-Commitment

### Core Variants

The topology ordering must survive three `N=8` variants:

```text
baseline_Z0
operator_X0
interior_Z3
```

Predicted order for all three:

```text
chain < ring < ladder
```

Claim rule:

- at least 10 fit-valid rows per topology;
- observed order exactly `chain < ring < ladder`;
- both adjacent gaps clear
  `3 * sqrt(SE_left^2 + SE_right^2)`.

### Coupling-Scale Check

The Hamiltonian is rescaled after certification:

```text
H -> 0.5 H
H -> 2.0 H
```

Because the Liouvillian is linear in `H`, the expected alpha ratios are:

```text
alpha(0.5 H) / alpha(H) ~= 0.5
alpha(2.0 H) / alpha(H) ~= 2.0
```

Pass windows:

```text
0.45 <= alpha(0.5 H) / alpha(H) <= 0.55
1.90 <= alpha(2.0 H) / alpha(H) <= 2.10
```

### N=10 Spot Check

The `N=10` check is deliberately a spot check because dense diagonalization is
expensive.  It is not required to clear the same 3-SE rule.  It uses a cheaper
spacing-ratio certification rather than a full SFF reference ensemble.  It must
only have at least one fit-valid row per topology and preserve the observed
order:

```text
chain < ring < ladder
```

If it is too sparse, the result is labeled inconclusive rather than a failed
core falsifier.

## Decision Rule

The candidate receives `krylov_candidate_robustness_pass` only if:

1. all three `N=8` core variants pass;
2. all three topologies pass the scale-half and scale-two checks;
3. the `N=10` spot check preserves the order.

If the first two pass but `N=10` is too sparse or fails, the status is:

```text
krylov_candidate_core_robust_n10_inconclusive
```

If any core variant or scale check fails, the status is:

```text
krylov_candidate_robustness_failed
```

## Result

Verdict:

```text
krylov_candidate_robustness_failed
```

This is a strict pre-commitment failure, not an ordering reversal.  The
topology order survived every numerical variant, but `operator_X0` on the
ladder produced only `7` fit-valid rows, below the pre-committed `10` row
minimum.

### Core N=8 Results

| variant | topology | fit-valid | mean alpha | SE(alpha) | mean R2 |
|---|---:|---:|---:|---:|---:|
| baseline_Z0 | chain | 15/18 | 0.3666 | 0.0037 | 0.9827 |
| baseline_Z0 | ring | 18/18 | 0.4483 | 0.0025 | 0.9936 |
| baseline_Z0 | ladder | 12/18 | 0.5280 | 0.0079 | 0.9304 |
| operator_X0 | chain | 15/18 | 0.3601 | 0.0031 | 0.9810 |
| operator_X0 | ring | 18/18 | 0.4447 | 0.0030 | 0.9906 |
| operator_X0 | ladder | 7/18 | 0.4901 | 0.0101 | 0.9219 |
| interior_Z3 | chain | 15/18 | 0.3808 | 0.0057 | 0.9799 |
| interior_Z3 | ring | 18/18 | 0.4480 | 0.0055 | 0.9935 |
| interior_Z3 | ladder | 11/18 | 0.5212 | 0.0044 | 0.9234 |

Observed order in all three variants:

```text
chain < ring < ladder
```

Adjacent tests:

```text
baseline_Z0:
  chain -> ring difference = 0.08176, 3-SE threshold = 0.01353
  ring -> ladder difference = 0.07965, 3-SE threshold = 0.02489

operator_X0:
  chain -> ring difference = 0.08464, 3-SE threshold = 0.01277
  ring -> ladder difference = 0.04541, 3-SE threshold = 0.03165

interior_Z3:
  chain -> ring difference = 0.06728, 3-SE threshold = 0.02365
  ring -> ladder difference = 0.07316, 3-SE threshold = 0.02105
```

The `operator_X0` numerical gaps clear the 3-SE threshold, but the ladder row
count is too sparse to satisfy the declared robustness rule.

### Coupling-Scale Check

| topology | alpha(0.5H)/alpha(H) | alpha(2H)/alpha(H) | pass |
|---|---:|---:|---|
| chain | 0.5000 | 2.0000 | yes |
| ring | 0.5000 | 2.0000 | yes |
| ladder | 0.5000 | 2.0000 | yes |

The Liouvillian normalization is behaving exactly as expected.

### N=10 Spot Check

| topology | fit-valid | mean alpha | mean R2 |
|---|---:|---:|---:|
| chain | 1/1 | 0.3488 | 0.9842 |
| ring | 1/1 | 0.4259 | 0.9888 |
| ladder | 1/1 | 0.6660 | 0.9703 |

Observed order:

```text
chain < ring < ladder
```

This is only a spot check.  It supports the direction of the candidate but does
not supply statistical weight.

## Interpretation

The strict robustness upgrade is not allowed, because one core variant failed
the pre-committed row-count requirement.  The current status should therefore
remain below "robust topology prediction."

The useful finding is narrower:

```text
The chain < ring < ladder Krylov-alpha ordering survives alternate operator,
alternate site, exact coupling rescaling, and a one-seed N=10 spot check, but
operator_X0 on the ladder is too sparse under the fixed R2 >= 0.90 Lanczos
window to certify full robustness.
```

The next move should not be another observable.  It should diagnose whether the
ladder `X_0` sparsity is a fit-window artifact or a real operator-dependence:

- inspect ladder `X_0` Lanczos curves directly;
- test a symmetry-adapted or rung-centered `X` operator;
- run additional ladder seeds only for `operator_X0`;
- optionally compare fixed fit window against a data-selected linear window.

Until that diagnostic is done, the Krylov result is best labeled:

```text
candidate_survives_directionally_but_strict_robustness_not_certified
```
