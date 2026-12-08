# Phase 10 Top-K Pauli Truncation

## Purpose

This is Path B Stage 1.5.  The `N=14` feasibility probe showed that the
existing matrix-free Pauli-string Lanczos pipeline reaches a valid ladder
window, but is not practical for ensembles.  This artifact tests the simplest
operator-support upgrade: after each Krylov step, keep only the `K`
largest-magnitude Pauli-string coefficients.

This artifact validates a method.  It does not run `N=14` ladder ensembles and
does not make a new alpha-scaling claim.

## Pre-Commitment

The truncation family is fixed before execution:

```text
K in {1e4, 1e5, 1e6, infinity}
```

The validation gates are:

1. `N=8` identity/equivalence:
   `K = infinity` must reproduce the dense `N=8` alpha values to
   `<= 1e-5`.
2. `N=12` K-sweep:
   for chain, ring, and ladder, finite `K` must converge to the `K=infinity`
   reference.
3. Certification:
   the smallest `K <= 1e6` whose alpha is stable within the declared tolerance
   for all three topologies is the only `K` allowed for later `N=14` ladder
   work.

If ladder needs `K > 1e7`, or if finite `K` introduces systematic alpha bias,
top-K is not certified.  The next move is norm-preserving truncation or MPO
Krylov, not an `N=14` ladder ensemble at an uncertified `K`.

## Wall-Clock Guard

Every row has a hard per-row guard in the runner:

```text
wallclock_guard_seconds = 1800
```

The guard is reported in the output.  A guarded row is not certification data
unless it already reached a valid comparison window before stopping and the
decision rule explicitly allows that comparison.

## Result

`N=8` identity/equivalence is complete and passed.  With `K = infinity`,
the top-K runner reproduces the existing dense `N=8` alpha references for
all 9 rows:

```text
topologies = chain, ring, ladder
seeds      = 0, 1, 2
passed     = 9 / 9
max |alpha_topk - alpha_dense| = 8.37e-6
tolerance  = 1e-5
```

This verifies that the top-K infrastructure is an identity transform when no
truncation is triggered.  It does not certify finite `K`.

The `N=12` K-sweep is complete for seed `0` on chain, ring, and ladder:

| Topology | K | Alpha | Delta from K=inf | Max active strings | Result |
| --- | ---: | ---: | ---: | ---: | --- |
| chain | 1e4 | 0.362299 | 0.000000 | 10,000 | stable |
| chain | 1e5 | 0.362299 | 0.000000 | 45,297 | stable |
| chain | 1e6 | 0.362299 | 0.000000 | 45,297 | stable |
| chain | inf | 0.362299 | 0.000000 | 45,297 | reference |
| ring | 1e4 | 0.428629 | 0.005970 | 10,000 | stable |
| ring | 1e5 | 0.434600 | 0.000000 | 100,000 | stable |
| ring | 1e6 | 0.434600 | 0.000000 | 558,319 | stable |
| ring | inf | 0.434600 | 0.000000 | 558,319 | reference |
| ladder | 1e4 | 0.622507 | 0.072661 | 10,000 | failed |
| ladder | 1e5 | 0.694008 | 0.001160 | 100,000 | stable |
| ladder | 1e6 | 0.695168 | 0.000000 | 1,000,000 | stable |
| ladder | inf | 0.695168 | 0.000000 | 6,844,193 | reference |
```

The pre-committed stability tolerance is:

```text
|alpha_K - alpha_inf| <= 0.02
```

Therefore the certified top-K value is:

```text
K = 100000
```

`K=10000` is not certified because it biases the ladder alpha by
`0.072661`, well outside tolerance.  `K=100000` is the smallest value that
passes all three `N=12` topologies, and is the only finite-K setting allowed
for the next `N=14` ladder probe unless a later artifact pre-commits and
validates a different truncation rule.

The runner is resumable through:

```text
codex/phase10_topk_pauli_truncation.cache.jsonl
```

Current verdict:

```text
topk_certified_for_stage2
```
