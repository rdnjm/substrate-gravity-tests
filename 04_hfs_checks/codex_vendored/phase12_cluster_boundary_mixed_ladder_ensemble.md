# Phase 12 Cluster-Boundary Mixed-Ladder Ensemble

## Purpose

This artifact runs the pre-registered mixed-ladder boundary series from
`phase12_cluster_boundary_sharpening.py`.

It asks whether the certified degree-2-like versus degree-3 ladder separation
is:

```text
sharp
smooth
mixed/noisy
```

## Locked Graph Set

All graphs use `N=10` and a `2 x 5` ladder base.  Diagonals are added from
`top_i` to `bottom_(i+1)`.

| Graph | Added diagonals | Mean degree |
| --- | ---: | ---: |
| `mixed_ladder_n10_diag0` | 0 | `2.6` |
| `mixed_ladder_n10_diag1` | 1 | `2.8` |
| `mixed_ladder_n10_diag2` | 2 | `3.0` |
| `mixed_ladder_n10_diag3` | 3 | `3.2` |
| `mixed_ladder_n10_diag4` | 4 | `3.4` |

## Locked Method

- Hamiltonian: symmetry-broken mixed-field Ising.
- Parameters: `J=1`, `h_x=0.9`, `h_z=0.7`, disorder scale `0.19`.
- Seeds per graph: `30`.
- Truncation: top-K Pauli truncation with `K=100000`.
- Window-robust alpha: inherited Phase 9 window family.
- Wallclock guard: `1800s` per seed.
- Chaos gate: pre-applied family gate from the calibrated Hamiltonian class.

## Pre-Committed Prediction

Predictions are a linear interpolation between the existing `N=14`
degree-2-like cluster center and the `N=14` ladder center:

```text
low cluster: degree = 1.928571, alpha = 0.415608
ladder:      degree = 2.714286, alpha = 0.720804
slope:       0.388432
```

| Graph | Predicted alpha |
| --- | ---: |
| `mixed_ladder_n10_diag0` | `0.676427` |
| `mixed_ladder_n10_diag1` | `0.754114` |
| `mixed_ladder_n10_diag2` | `0.831800` |
| `mixed_ladder_n10_diag3` | `0.909487` |
| `mixed_ladder_n10_diag4` | `0.987173` |

## Decision Rule

Smooth boundary:

```text
5/5 points within 2 sigma of the interpolation and no adjacent 3-sigma jump.
```

Sharp boundary:

```text
monotone sequence with exactly one adjacent 3-sigma jump.
```

Mixed boundary:

```text
monotone sequence but neither smooth nor sharp.
```

Noisy / structural boundary:

```text
nonmonotone sequence or underpowered rows.
```

## Status

Complete.  The script ran all `150/150` rows:

```text
5 graphs x 30 seeds
150 valid window-robust alpha rows
0 wallclock-guard exclusions
```

## Results

| Graph | Mean degree | Mean alpha | Combined uncertainty | Prediction sigma |
| --- | ---: | ---: | ---: | ---: |
| `mixed_ladder_n10_diag0` | `2.6` | `0.726563` | `0.043894` | `1.143` |
| `mixed_ladder_n10_diag1` | `2.8` | `0.617849` | `0.031696` | `4.299` |
| `mixed_ladder_n10_diag2` | `3.0` | `0.638129` | `0.067910` | `2.852` |
| `mixed_ladder_n10_diag3` | `3.2` | `0.784402` | `0.052523` | `2.381` |
| `mixed_ladder_n10_diag4` | `3.4` | `0.786147` | `0.036497` | `5.508` |

Adjacent steps:

| Pair | Delta alpha | Sigma |
| --- | ---: | ---: |
| `diag0 -> diag1` | `-0.108714` | `-2.008` |
| `diag1 -> diag2` | `0.020280` | `0.271` |
| `diag2 -> diag3` | `0.146273` | `1.704` |
| `diag3 -> diag4` | `0.001745` | `0.027` |

## Verdict

The pre-committed verdict is:

```text
nonmonotone_or_noisy_boundary
```

Meaning:

```text
Mixed-ladder topology introduces structure beyond a simple degree boundary.
```

The smooth-boundary rule fails because the sequence is not monotone and several
points miss the interpolation band by more than `2 sigma`.

The sharp-boundary rule fails because no adjacent step clears `3 sigma`, and
the first measured step goes downward rather than upward.

## Interpretation

This does not retire the previously certified endpoint result:

```text
degree-2-like chain/ring separates from ordinary ladder across N = 8, 10, 12
pilot, and 14.
```

It does prevent a stronger boundary claim.  The new data says the transition
between low-connectivity and ladder-like behavior is not controlled by mean
degree alone in this mixed-ladder family.  The `diag0` ordinary `2x5` ladder
already lands near the high-alpha side, while adding one or two diagonals lowers
alpha before the series rebounds at `diag3` and `diag4`.

Safe updated scope:

```text
The cluster separation is endpoint-certified, but the intermediate boundary is
structural/nonmonotone at N=10.  Mixed local geometry cannot be reduced to a
simple mean-degree threshold in this probe.
```

Sharper qualitative interpretation:

```text
Cluster membership depends on the presence and arrangement of higher-connectivity
local structure, not on average graph degree alone.
```

## Reproduction

```powershell
python codex\phase12_cluster_boundary_mixed_ladder_ensemble.py
python codex\phase12_cluster_boundary_mixed_ladder_ensemble.py --include-rows
```
