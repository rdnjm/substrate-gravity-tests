# Phase 10 N=14 Feasibility Probe

## Purpose

This is Path B Stage 1.  It does not make a new physics claim and does not run
an ensemble.  It asks whether the existing matrix-free Pauli-string
Liouvillian Lanczos pipeline can reach `N=14` for the three load-bearing
topologies:

- chain
- ring
- ladder

The output is a feasibility table, not a certification table.

## Locked Discipline

The Phase 9 lessons carry forward:

- alpha extraction uses the pre-declared window family from
  `phase9_window_robust_alpha_extraction.py`;
- a run is feasible only if it reaches a valid window before the active
  Pauli-support cap or wall-clock guard;
- the `N=12` sparse result must be reproduced by the profiled infrastructure
  before any `N=14` conclusion is allowed;
- any later functional law must still use fresh blind tests;
- if Stage 4 fails to produce a quantitative law, Path B closes with the
  qualitative connectivity claim rather than inventing a new post-hoc stage;
- if `N=14` ladder cannot reach fit-valid even after truncation upgrades,
  Path B closes or pivots to a different methodology.

## Probe Definition

Each row uses:

- `N = 14` for the feasibility probe;
- seed `0`;
- active Pauli-string cap `1e7`;
- coefficient threshold `1e-10`;
- maximum Krylov steps `24`;
- initial operator `Z_0`;
- the same symmetry-broken mixed-field Ising Hamiltonian family used by the
  Phase 9 matrix-free artifacts.

For each topology, the script records:

- active Pauli-string count at every Krylov step;
- cap-hit step and whether the cap is before, during, or after a valid window;
- wall-clock time per step;
- peak working-set memory when available;
- peak Python allocation from `tracemalloc`;
- automatic `fit_lanczos` alpha as a compatibility diagnostic;
- window-robust median alpha as the Stage 1 extraction diagnostic.

## Decision Rule

The pre-committed Stage 1 decision is:

- all three topologies feasible at the current cap -> proceed directly to
  Stage 2 `N=14` window-robust ensembles;
- chain and ring feasible, ladder blocked -> Stage 1.5 truncation-method
  upgrade before any `N=14` ensemble;
- none or only one topology feasible -> Stage 1.5 overhaul is required before
  continuing Path B.

The `N=12` equivalence rerun is a gate.  If it fails, no `N=14` feasibility
conclusion is allowed.

## Result

Executed as a single-seed feasibility probe with a `1e7` active-string cap.

| Topology | Fit reached before cap? | Practical full probe complete? | Valid windows | Max active strings | Wall seconds | Window-robust alpha |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| chain | yes | yes | 23/23 | 45,324 | 19.63 | 0.3716 |
| ring | yes | yes | 23/23 | 556,453 | 299.41 | 0.4750 |
| ladder | yes | no | 23/23 | 4,331,346 | 1646.96 | 0.6895 |

The ladder row is the blocker.  It reaches every pre-declared robust window
and does not hit the `1e7` cap, but the profiled run stops under the wall-clock
guard after 21 Lanczos coefficients.  The late-step cost is already severe:
the largest recorded ladder step takes about `891` seconds and the traced
Python allocation peaks near `2.08 GB`.

The `N=12` equivalence gate passes at the completed profiled depth:

| Topology | Compared steps | Alpha delta | Passed? |
| --- | ---: | ---: | --- |
| chain | 24 | 0.0 | yes |
| ring | 24 | 0.0 | yes |
| ladder | 20 | 0.0 | yes |

For ladder, the equivalence comparison is depth-matched because full
`tracemalloc` profiling beyond the completed depth is itself impractical.  A
one-hour unguarded profiling attempt did not complete and was stopped.

## Verdict

Stage 1 outcome:

```text
stage1_fit_reached_but_not_practically_ensemble_ready
```

Meaning:

```text
All N=14 topologies reach a valid window before the support cap, but ladder is
too slow under the current profiled matrix-free implementation for ensemble
work.
```

Next stage:

```text
stage1_5_truncation_method_upgrade
```

The result does not support moving directly to `N=14` ensembles.  The existing
matrix-free Pauli-string pipeline reaches the numerical window, but ladder
operator-support growth makes the current representation practically
insufficient for Path B Stage 2.

## Reproduction

Run:

```powershell
python codex\phase10_n14_feasibility_probe.py --run
```

The runner is resumable through
`codex/phase10_n14_feasibility_probe.cache.jsonl`.  Use `--max-new` for
bounded local execution if a row is expected to be long-running.
