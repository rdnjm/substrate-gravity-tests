# Substrate toy model, v7 / v7b / v8

The corrected qubit toy models from the October substrate work: do "write-back" and "one-way" rendering differ, and
does the rendered geometry respond to injected energy? These are copies of the files in the full toy-model repository
(`substrate-toy-model.zip`), unchanged. They were re-tested on 4 Dec 2026 (see the last section).

**Result:** with corrected measurements and pre-registered decision rules, no observable here distinguishes write-back
from one-way rendering, and the geometry response is not singled out by energy. Full numbers:
`reports/v7_results_note.md`.

## Files

| File | What it is | Run |
|---|---|---|
| `src/substrate_toy_model_v7.py` | v7: exact state vector, N qubits on a ring, TFIM two-qubit gates; corrected kick response (evolved reference, energy-matched +ΔE / 0 / −ΔE kicks, fixed MI→distance map, random-pairing control, per-seed statistics). The docstring lists every change from v5 and the pre-registered readouts | `python src/substrate_toy_model_v7.py --sizes 10 12 14 16 18 --seeds 10 --procs 5` (writes `v7_results_runs.csv`, `v7_results_profiles.csv`); `--post fixed` for the v5-style post-kick dynamics; `--selftest` |
| `src/substrate_energy_response_v7b.py` | Run 1: 44 equal-disturbance kicks per state; share of the response along the energy direction, with placebo and positive controls (imports v7) | `python src/substrate_energy_response_v7b.py --sizes 12 14 16 18 --seeds 20 --procs 5` |
| `src/substrate_groundstate_v8.py` | Run 2: exact ground state of the near-critical Ising ring (J = 1, h = 1.05), Krylov time evolution, coupling-feedback write-back with permuted-feedback controls (imports v7) | `python src/substrate_groundstate_v8.py --stage A` (benchmarks); `--stage BC --sizes 10 12 14 16 --procs 5` |
| `src/analyze_v7.py` | Summaries: mean ± SE over seeds, paired mode differences; keeps only runs where all three kicks hit their energy targets | imported |
| `scripts/beta_scan_v7.py` | Write-back feedback-strength scan (writes `v7_beta_scan_fine.csv` to the current directory) | `python scripts/beta_scan_v7.py` |
| `results/` | Saved outputs behind every table: `v7_own_runs.csv`, `v7_fixed_runs.csv`, profiles, summaries, β scans, `v7b_energy_response.csv`, `v7c_N18_fresh.csv` (pre-registered replication), `v8_stageA.json`, `v8_forms*.csv`, `v5_kick_control.csv` (the v5 artefact check) | |
| `preregistrations/` | `prereg_confirmation_run.md` (v7c replication), `prereg_run2_groundstate.md` (v8) | |
| `figures/` | `v7_results.png`, `v7b_energy_response.png`, `v8_groundstate_results.png` | |
| `ERRATA.md` | The v1–v5 comparison error that v7 corrects | |

Requirements: numpy, scipy, pandas (`requirements.txt`). Memory is 16·2^N bytes per state (N = 18: 4 MB; N = 22: 64 MB).
Scripts set `OMP_NUM_THREADS=1`; use `--procs` for parallel seeds.

## Known edge case in the kick selection (documented 4 Dec 2026)

If no candidate local unitary reaches the +0.01 energy target within tolerance (0.003), `select_kicks` falls back to
the closest one. That fallback can also lie within tolerance of the zero target. Because the "zero" kick is the
candidate whose disturbance best matches the "plus" kick, both kicks can then be the same operation, and A_plus − A_zero
is trivially 0. `--selftest` shows this for its test state (N = 10, seed 3: dE = +0.00198 for both).
- In the saved runs it happened in 2 of 360 (`own`) and 1 of 150 (`fixed`), all one-way at N = 10 or 20. The +ΔE
  target was missed in 8 and 5 runs respectively.
- Those runs carry `hit_plus = False`, and `analyze_v7.py` excludes them (`all_hit`). Including them would change the
  one-way energy specificity r_E only from 0.097 to 0.096 (± 0.025).
- No reported conclusion changes. A cleaner fix would forbid the zero kick from reusing the plus candidate.

## Re-test (4 Dec 2026)

- `--selftest` (v7) passes at machine precision:
  - Bell-pair MI = 2 bits;
  - local kicks leave MI unchanged (2×10⁻¹⁵);
  - kick energy from the 4-site RDM equals the full-ring energy change (3×10⁻¹⁵);
  - no response outside the light cone (1×10⁻¹⁵).
- v7 at N = 10 with 2 seeds, v7b at N = 12 with 1 seed, and v8 stage A at N = 10, 12 all run (1–2 s each). All v7
  kicks hit their targets.
- v8 benchmarks: E₀ equals the free-fermion value to 5×10⁻¹⁵; c = 0.503 (N = 10) and 0.502 (N = 12) at h = 1 (exact
  ½); light-cone front speed 1.82 (limit 2).
