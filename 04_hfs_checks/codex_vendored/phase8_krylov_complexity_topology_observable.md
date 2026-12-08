# Phase 8 Krylov Complexity Topology Observable

## Purpose

This artifact tests topology-dependent operator growth using Lanczos
coefficients in Krylov/operator space.

It is the pre-committed pivot after:

- OTOC became finite-window limited;
- SFF plateau normalization passed but Thouless-window extraction failed at
  `N=8`.

Krylov growth avoids OTOC pair-distance choices and SFF unfolding/ramp-window
matching.  It works directly with the Liouvillian action on an initial local
operator.

## Method

For a certified Hamiltonian `H` and starting operator `O_0 = Z_0`, use the
Hilbert-Schmidt inner product

```text
<A,B> = Tr(A^\dagger B) / D
```

and build the Krylov basis from the Liouvillian

```text
L(O) = i [H, O].
```

The Lanczos coefficients `b_n` are extracted from the recursion.  In chaotic
operator-growth regimes one expects an approximately linear window

```text
b_n ~= alpha n + gamma.
```

The coefficient `alpha` is the primary topology observable.  The intercept
`gamma` is recorded as secondary structure.

## Pre-Commitment

### Prediction 1: Alpha Ordering

Predicted ordering:

```text
chain < ring < ladder
```

Rationale: at fixed coupling scale, more connected substrate graphs should
support faster operator growth.  The open chain is least connected, the ring
removes boundary endpoints, and the ladder has the largest edge density among
the three `N=8` graphs.

### Prediction 2: Alpha Magnitude

`alpha` should be order-one in the local coupling scale `J = 1`.

Sanity band:

```text
0.05 <= alpha <= 10
```

Values far outside this band indicate normalization or Lanczos instability, not
physics.

### Prediction 3: Gamma Ordering

The secondary intercept `gamma` is predicted to follow the same qualitative
ordering:

```text
chain <= ring <= ladder
```

This is not part of the signature claim rule.  It is recorded as a consistency
diagnostic only.

### Fit Rule

The linear Krylov window is fixed before execution:

```text
n = 4 ... min(24, len(b)-4)
```

A row is fit-valid only if:

- at least 12 Lanczos coefficients are available;
- the fixed linear window has at least 8 points;
- linear-fit `R2 >= 0.90`;
- `alpha` lies in the sanity band.

### Decision Rule

A topology signature is claimed only if:

1. all three topology means are fit-valid with at least 10 rows each;
2. the observed alpha ordering is `chain < ring < ladder`;
3. adjacent alpha means differ by at least
   `3 * sqrt(SE_a^2 + SE_b^2)`;
4. mean alpha values are order-one under the sanity band.

If the ordering is statistically significant but opposite to prediction, the
result is labeled an unexpected finding, not a claimed signature.

If alpha values overlap or the row extraction is too sparse, no signature is
claimed.

### Pivot Rule

If Krylov also produces no signature, the next step is not another small-`N`
observable.  The next step is a larger-`N` sparse-methods implementation,
preferably revisiting SFF because it has the cleanest observable definition and
the least operator-choice freedom.

## Result

Verdict: `krylov_topology_signature_candidate`.

The Krylov observable produced the first topology-dependent signal that clears
the pre-committed rule.

| topology | certified | fit-valid | mean alpha | SE(alpha) | mean gamma | mean R2 |
|---|---:|---:|---:|---:|---:|---:|
| chain | 24/30 | 24/30 | 0.3754 | 0.0033 | 1.8327 | 0.9833 |
| ring | 24/30 | 24/30 | 0.4462 | 0.0039 | 2.7010 | 0.9931 |
| ladder | 26/30 | 25/30 | 0.5207 | 0.0038 | 3.6758 | 0.9260 |

The observed alpha ordering matches the pre-commitment:

```text
chain < ring < ladder
```

Adjacent tests:

```text
chain vs ring:
  difference = 0.07085
  3-SE threshold = 0.01533
  pass = true

ring vs ladder:
  difference = 0.07443
  3-SE threshold = 0.01625
  pass = true
```

The alpha values are order-one in the local coupling scale and sit inside the
pre-committed sanity band:

```text
0.05 <= alpha <= 10
```

The secondary gamma diagnostic also follows the predicted order:

```text
chain < ring < ladder
```

## Interpretation

This is a candidate topology signature at toy scale.  It is stronger than the
OTOC and SFF attempts because:

- it passes after the failed OTOC and SFF routes;
- it avoids OTOC exponential-window selection;
- it avoids SFF unfolding/GOE-window matching;
- it has enough fit-valid rows in all three topologies;
- it matches a pre-committed ordering and clears the pre-committed statistical
  threshold.

It is still not a physical-scale prediction.  The current claim is:

```text
At N=8, certified symmetry-broken mixed-field substrate Hamiltonians show
topology-ordered Krylov operator-growth rates under the fixed Lanczos
extraction rule.
```

## Next Step

The next required check is not another observable.  It is a robustness pass on
this candidate:

- rerun with at least one additional starting operator, such as `X_0`;
- test at least one bulk/interior site instead of only site `0`;
- run a smaller seed count at `N=10` if dense exact diagonalization remains
tractable;
- check whether alpha scales with coupling strength by rescaling the
Hamiltonian.

Only after these checks survive should the candidate be upgraded from
`toy-scale candidate` to a stronger topology-prediction claim.
