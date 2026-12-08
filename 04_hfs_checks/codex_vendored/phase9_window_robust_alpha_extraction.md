# Phase 9 Window-Robust Alpha Extraction

## Purpose

The N=12 window robustness diagnostic showed that changing from `[4,16]` to
`[2,14]` materially shifts Krylov alpha.  Therefore the original N=8
single-window certification must be revalidated before any N=12 ensemble claim
can proceed.

This artifact revalidates the load-bearing N=8 baseline topology signature with
window-systematic uncertainty included.

## Pre-Commitment

### Window Family

Use the pre-declared family:

```text
start in {2, 3, 4, 5, 6}
end   in {12, 14, 16, 18, 20}
end - start >= 8
```

This includes both the original `[4,16]` window and the rejected rescue
`[2,14]` window.

### Validity

A window is valid for a seed iff:

```text
R2 >= 0.90
0.05 <= alpha <= 10
```

### Primary Estimator

The certification claim uses the median estimator:

```text
alpha_seed = median(alpha_window over valid windows)
```

The mean estimator is also reported for transparency, but it is not the
certification estimator.

### Uncertainty

Per topology:

```text
statistical SE = SE over seed-level alpha_seed
window systematic = median per-seed std(alpha_window)
combined uncertainty = sqrt(statistical_SE^2 + window_systematic^2)
```

### Decision Rule

The N=8 topology certification survives only if:

```text
chain < ring < ladder
```

and each adjacent gap is at least:

```text
3 * combined_gap_uncertainty
```

If the ordering survives at 2 sigma but not 3 sigma, the status is
`supported_not_certified`.

## Result

Verdict:

```text
n8_krylov_certification_retired_uncertainty_overlap
```

The median window-robust estimator preserves the numerical order:

```text
chain < ring < ladder
```

but the pre-committed combined-uncertainty test fails for `chain -> ring`.

### Topology Summary

| topology | valid seeds | mean alpha | statistical SE | window systematic | combined uncertainty |
|---|---:|---:|---:|---:|---:|
| chain | 24 | 0.398028 | 0.004197 | 0.025075 | 0.025424 |
| ring | 24 | 0.448963 | 0.005683 | 0.026698 | 0.027296 |
| ladder | 26 | 0.692676 | 0.007450 | 0.075634 | 0.076000 |

### Adjacent Tests

| pair | gap | combined gap uncertainty | sigma | pass |
|---|---:|---:|---:|---|
| chain -> ring | 0.050935 | 0.037302 | 1.365 | no |
| ring -> ladder | 0.243713 | 0.080753 | 3.018 | yes |

## Interpretation

The original N=8 full ordering certification does not survive the
window-robust methodology.

Retired claim:

```text
certified N=8 chain < ring < ladder topology ordering
```

Surviving partial result:

```text
N=8 ladder alpha remains robustly larger than ring under the combined
window-systematic uncertainty test.
```

The chain-vs-ring gap is still directionally positive, but it is not certified:

```text
sigma = 1.365
```

This means the program no longer has a certified full topology ordering as a
distinct prediction.  It has a partial N=8 window-robust separation involving
ladder, and all N=12 certification work must use this window-robust estimator
rather than a single fixed window.
