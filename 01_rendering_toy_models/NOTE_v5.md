# Note on v5

`substrate_toy_model_v5.py` reports a correlation of about -0.7 between distance from the kick and change in distance,
which was read at the time as "gravity-like locality". That reading is wrong. The function `energy_response` compares the
kicked state after three evolution steps with the geometry from *before* those steps, so the statistic measures ordinary
evolution and is present with no kick at all (r = 0.999 against the no-kick value across 360 runs, found in a later
corrected run). The file is kept unchanged as a worked example of a missing control. Do not cite its locality numbers.

**Added 3 Dec 2026 (review).** The same bug is in `substrate_toy_model_v3.py`, `substrate_toy_model_v4.py`, `run_14.py`
and `run_18.py`: each `energy_response` returns D(kicked, t+3) − D(before). With no kick at all, the v3–v5 code gives a
locality statistic of −0.87 (one-way) and −0.75 (write-back); the time-matched response correlation is positive
(+0.02 to +0.41) in every case (5 seeds × 8 distances; provisional). The locality numbers of those scripts, including
the 14/18-qubit "locality holds at every size" result reported on 16 Oct, are artefacts too. Only v1/v2 (no propagation)
and v6 (computes a time-matched reference; never run) are free of it. The "r = 0.999 across 360 runs" comes from
v7-era code that is not in this repository. Header notes were added to the affected scripts.
