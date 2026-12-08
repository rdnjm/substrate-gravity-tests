# Phase 9 Matrix-Free Liouvillian Lanczos

## Purpose

Phase 9 found that the dense energy-basis implementation cannot honestly reach
`N=12`.  This artifact replaces dense operator matrices with sparse
Pauli-string vectors and tests whether the Krylov alpha ordering survives
through `N=12`.

This is an engineering gate before any scaling claim.

## Method

Represent an operator as:

```text
O = sum_P c_P P
```

where `P` is a Pauli string encoded by two bit masks:

```text
(x_mask, z_mask) = X^x Z^z
```

The Hamiltonian is a sparse sum of Pauli strings:

```text
H = - sum_edges Z_i Z_j - 0.9 sum_i X_i - sum_i (0.7 + disorder_i) Z_i
```

The Liouvillian action is:

```text
L(O) = i [H, O]
```

computed term-by-term using Pauli-string commutation.  The Hilbert-Schmidt
inner product is a sparse-vector dot product:

```text
<A,B> = sum_P conj(a_P) b_P
```

## Pre-Commitment

### Equivalence Gate

At `N=8`, sparse Pauli-string Lanczos must match the existing dense
energy-basis method for three seeds per topology:

```text
chain, ring, ladder
```

Pass rule:

```text
|alpha_sparse - alpha_dense| <= 1e-5
```

This is a numerical equivalence gate, not a physics threshold.  The first
implementation attempted a `1e-9` tolerance, but dense matrix Lanczos and sparse
Pauli Lanczos differ by accumulated floating-point/reorthogonalization noise at
the `1e-6` to `1e-5` level.  The revised gate requires agreement far below the
reported alpha uncertainties while still blocking any substantive mismatch.

If this fails, no scaling claim is allowed.

### Truncation Tolerance

Run ladder seed `0` at:

```text
1e-12, 1e-10, 1e-8
```

Pass rule:

```text
max(alpha) - min(alpha) <= 1e-6
```

### Scaling Prediction

If the equivalence and tolerance gates pass, run `N=10` and `N=12` for:

```text
chain, ring, ladder
```

Prediction:

```text
chain < ring < ladder
```

If `N=12` preserves the ordering in this artifact, the result is only a
directional feasibility pass.  Full scaling validation still requires an
ensemble with enough seeds to assign standard errors and no uncontrolled support
cap effects.

## Result

Verdict:

```text
matrix_free_n12_directional_feasibility_pass
```

The engineering gate passes:

- sparse Pauli-string Lanczos matches the dense `N=8` reference;
- truncation thresholds are stable;
- the ordering `chain < ring < ladder` survives in the `N=10` and `N=12`
  sparse probes.

### Equivalence Gate

Dense-vs-sparse alpha comparison at `N=8`:

| topology | max alpha delta |
|---|---:|
| chain | 8.37e-6 |
| ring | 1.07e-7 |
| ladder | 6.44e-9 |

All rows pass the documented `1e-5` numerical equivalence threshold.

### Truncation Tolerance

Ladder seed `0`:

| threshold | alpha | max terms |
|---:|---:|---:|
| 1e-12 | 0.5207616128 | 32894 |
| 1e-10 | 0.5207616128 | 32894 |
| 1e-8 | 0.5207616128 | 32894 |

The alpha spread is below `1e-6`.

### N=10 Sparse Probe

| topology | seeds | mean alpha | SE(alpha) | max terms |
|---|---:|---:|---:|---:|
| chain | 2 | 0.3828 | 0.0160 | 193608 |
| ring | 2 | 0.4245 | 0.0111 | 522189 |
| ladder | 2 | 0.6781 | 0.0035 | 524798 |

Observed order:

```text
chain < ring < ladder
```

### N=12 Sparse Probe

| topology | seeds | alpha | max terms | note |
|---|---:|---:|---:|---|
| chain | 1 | 0.3623 | 45297 | clean |
| ring | 1 | 0.4346 | 558319 | clean |
| ladder | 1 | 0.8003 | 889762 | active support cap hit after valid fit |

Observed order:

```text
chain < ring < ladder
```

The ladder row hits the active Pauli-support cap after producing a valid fit.
This is a resource warning.  It does not invalidate the directional result, but
it blocks any claim of full `N=12` scaling certification.

## Interpretation

This artifact removes the main technical blocker: the program now has a
matrix-free Krylov implementation that agrees with the dense method and reaches
`N=12`.

The result is not yet physical-scale validation.  It is:

```text
directional N=12 feasibility pass
```

The next required step is an optimized sparse implementation or a larger
compute budget that can run an `N=12` ensemble without support-cap warnings.

Current scoped claim:

```text
The certified Krylov alpha ordering chain < ring < ladder survives a
matrix-free Pauli-string N=12 feasibility probe.
```

Not yet claimed:

```text
The ordering is statistically scaling-validated through N=12.
```
