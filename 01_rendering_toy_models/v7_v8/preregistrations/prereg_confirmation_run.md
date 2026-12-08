# Pre-registration: confirmation of the write-back vs random gap (Run 1 follow-up)
Written before running. Model, kicks, readouts and validity rule identical to substrate_energy_response_v7b.py.

Trigger: Run 1 gave write-back - random paired difference in pct_E = +0.22 +/- 0.07 at N = 18 (seeds 0-19),
not significant at N = 12-16.

Runs
- A: N = 18, modes write-back and random, fresh seeds 20-59 (40 pairs).
- B: N = 20, modes write-back and random, seeds 0-19 (20 pairs).
Validity: states with nonlin >= 0.1 excluded; a pair counts only if both members are valid. Counts reported.

Primary readout: paired difference d = pct_E(write-back) - pct_E(random), mean +/- SE over valid pairs.

Decision
- Confirmed: d > 0 by more than 2 SE in run A (fresh seeds, N = 18), AND d > 0 by more than 2 SE in run B (N = 20).
- Not confirmed: either run fails. The Run 1 N = 18 result is then treated as a statistical fluctuation and the
  pair-selection write-back rule is retired with this observable.
- Run 1 seeds 0-19 are NOT pooled into the decision (they triggered the test).
Secondary (reported, not decisive): eta_E per mode, pct_E per mode vs chance 0.5, pooled N = 18 over all 60 seeds.
