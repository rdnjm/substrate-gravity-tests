# Phase 9 Krylov Scaling And Graph-Family Expansion

## Purpose

The Phase 8 result is now a certified toy-scale topology signature:

```text
chain < ring < ladder
```

for Krylov alpha at `N=8` under the declared stress tests.

This artifact asks whether that result begins to scale or generalize.  It is
not allowed to upgrade the claim to physical scale unless the scaling and
graph-family checks pass.

## Pre-Commitment

### Scaling Prediction

The chain/ring/ladder ordering should survive directionally at `N=10`:

```text
chain10 < ring10 < ladder10
```

The `N=10` check is a small exact-diagonalization spot check.  It uses the
spacing-ratio gate because full SFF certification at `N=10` is expensive in the
current dense pipeline.

### N=12 Boundary

The current method diagonalizes the Hamiltonian and works in the energy basis.
At `N=12`, `D = 4096` and a single dense operator has:

```text
D^2 = 16,777,216 complex entries
```

This is already about `256 MiB` per complex operator before storing Krylov
basis vectors.  Therefore `N=12` is recorded as a method boundary for this
artifact.  It requires a separate sparse or matrix-free Liouvillian Lanczos
implementation.

### Connectivity Prediction

For uniform-ish graph families, alpha should increase roughly with mean degree:

```text
alpha ~= a + b <k>
```

This is a first diagnostic model, not a theorem.  The star graph is a
heterogeneity control and is not included in the linear connectivity fit.

Graph families:

```text
chain8
ring8
ladder8
square3x3
cube_d3
star8
```

Decision rule for this artifact:

- `chain8 < ring8 < ladder8` should survive;
- `chain10 < ring10 < ladder10` should survive directionally;
- graph-family alpha should roughly fit mean degree with `R2 >= 0.75`;
- this artifact can only produce partial scaling, not full scaling
  validation, because `N=12` is not run.

## Result

Verdict:

```text
phase9_directional_scaling_survives_graph_family_not_certified
```

The certified chain/ring/ladder direction survives the small scaling check, but
graph-family/connectivity generalization is not certified.

### Chain/Ring/Ladder Scaling

At `N=8`:

| graph | fit-valid | mean degree | mean alpha | SE(alpha) |
|---|---:|---:|---:|---:|
| chain8 | 11/12 | 1.75 | 0.3684 | 0.0060 |
| ring8 | 10/12 | 2.00 | 0.4382 | 0.0056 |
| ladder8 | 9/12 | 2.50 | 0.5362 | 0.0083 |

Observed order:

```text
chain8 < ring8 < ladder8
```

At `N=10`:

| graph | fit-valid | mean degree | mean alpha | mean R2 |
|---|---:|---:|---:|---:|
| chain10 | 1/1 | 1.80 | 0.3654 | 0.9866 |
| ring10 | 1/1 | 2.00 | 0.4104 | 0.9910 |
| ladder10 | 1/1 | 2.60 | 0.6392 | 0.9718 |

Observed order:

```text
chain10 < ring10 < ladder10
```

This supports directional survival through `N=10`, but it is only a spot check
and does not supply `N=10` ensemble statistics.

### Graph-Family Expansion

| graph | fit-valid | mean degree | Laplacian gap | mean alpha | status |
|---|---:|---:|---:|---:|---|
| chain8 | 11/12 | 1.75 | 0.1522 | 0.3684 | usable |
| ring8 | 10/12 | 2.00 | 0.5858 | 0.4382 | usable |
| ladder8 | 9/12 | 2.50 | 0.5858 | 0.5362 | usable |
| square3x3 | 9/12 | 2.6667 | 1.0000 | 0.6600 | usable |
| cube_d3 | 3/12 | 3.00 | 2.0000 | 0.5514 | too sparse |
| star8 | 0/12 | 1.75 | 1.0000 | n/a | uncertified |

The simple mean-degree model gives:

```text
alpha = 0.0718 + 0.1842 <k>
R2 = 0.6921
```

This misses the pre-committed `R2 >= 0.75` threshold.

Residuals:

```text
chain8    -0.0258
ring8     -0.0020
ladder8   +0.0039
square3x3 +0.0970
cube_d3   -0.0731
```

So mean degree alone is not enough.  The square lattice sits high relative to
the fit, while the cube sits low and is too sparse to use confidently.  The
star graph fails the chaos gate entirely under the current certification rule.

### N=12 Boundary

`N=12` was not run.  This is a method boundary, not a negative result.

The current implementation diagonalizes the dense Hamiltonian and works in the
energy basis.  At `N=12`:

```text
D = 4096
D^2 = 16,777,216 complex operator entries
single dense complex operator ~= 256 MiB
```

Storing a reorthogonalized Krylov basis in operator space is therefore not
reasonable with the current dense method.  `N=12` requires a separate
sparse/matrix-free Liouvillian Lanczos implementation.

## Interpretation

The certified toy-scale signature survives directionally beyond its original
setup:

```text
chain < ring < ladder
```

is seen at both `N=8` and the `N=10` spot check.

But Phase 9 does not certify physical-scale or graph-family generalization.
There are two unresolved issues:

1. The graph-family result is not cleanly explained by mean degree alone.
2. The current method cannot honestly reach `N=12`.

Current status:

```text
partial scaling: direction survives, graph-family/connectivity validation open
```

The next work should be one of:

- a sparse/matrix-free Liouvillian Lanczos implementation for `N=12`;
- a graph-family diagnostic with more seeds for `cube_d3`, a replacement for
  `star8`, and a better predictor than mean degree, such as Laplacian gap,
  degree variance, or local degree at the seeded operator site.
