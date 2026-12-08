# Errata

## Legacy locality statistic (v1–v5, run_14, run_18)
Every legacy script returns `D[0, 2:], (D2 - D)[0, 2:]`, where `D` is the geometry *before* the three response steps and
`D2` the kicked geometry *after* them. The unkicked state is evolved but its geometry is never recomputed, so the
"locality" correlation mostly measures ordinary evolution (regression of distances to their mean).

| v5, N = 10, 5 seeds | one-way | write-back |
|---|---|---|
| as written | −0.78 | −0.70 |
| no kick at all | −0.87 | −0.75 |
| kicked vs evolved unkicked copy | +0.40 | +0.10 |

Across 360 v7 runs the legacy statistic with and without the kick correlates at r = 0.9987 (typical per-run difference
0.004). All "gravity-like locality" values quoted for v2–v5 and 14/18 qubits are withdrawn. Not affected: stability
values and the v1 freezing diagnosis. Also, v5's +0.05 kick was calibrated on the energy of pair (0,1) only; as a change
of total energy it is out of reach of local rotations in most one-way states.

## Corrections made during this project
- v7 results note: zero/plus response ratio stated as 80–100 % for all modes; correct only for one-way (74–98 %).
- v7 results note: Run 1 positive-control values for write-back/random quoted from unfiltered states; corrected to the
  pre-registered valid subset (0.39 / 0.47).
