# Verification of the v7 / v7b / v8 toy models (4 Dec 2026)

Archive checked: `substrate_toy_model_v7_v8.zip` (supplied by the author on 4 Dec 2026), added here unchanged.
Purpose: trace the section 1 numbers of the top-level README, which the review of 3 Dec 2026 could not check.

## 1. README numbers recomputed from the committed outputs

| README claim | Recomputed | Source file |
|---|---|---|
| Legacy statistic with vs without kick, r = 0.999 over 360 runs | r = 0.9987, n = 360 (median per-run difference 0.0037); `--post fixed` runs: r = 0.9990, n = 150 | `results/v7_own_runs.csv`, `v7_fixed_runs.csv` |
| Write-back vs random: no readout beyond 2.6 SE | max \|z\| = 2.62 (r_E, N = 14, −0.197 ± 0.075) | `results/v7_paired_mode_differences.csv` |
| Energy specificity r_E: one-way 0.097 ± 0.026, write-back −0.020 ± 0.024, random −0.010 ± 0.023 | identical (112 / 120 / 120 runs with all kicks on target) | `results/v7_own_runs.csv` |
| v7b Run 1, N = 18 gap +0.22 ± 0.07 | +0.217 ± 0.071 (17 valid pairs) | `results/v7b_energy_response.csv` |
| Replication, fresh seeds 20–59: −0.04 ± 0.06 | −0.038 ± 0.057, z = −0.66 (35 valid pairs); all 60 seeds: +0.046 ± 0.048 | `results/v7c_N18_fresh.csv` |
| v8 ground-state energy to 10⁻¹⁴ | max \|E₀ − E₀(free fermion)\| = 4.3×10⁻¹⁴ (N = 10–18) | `results/v8_stageA.json` |
| c = 0.502 | 0.5029, 0.5024, 0.5021, 0.5018, 0.5016 (N = 10–18, h = J) | `results/v8_stageA.json` |
| light-cone speed ≈ 2 | 1.82, 1.96, 1.99, 1.96 (N = 12–18) | `results/v8_stageA.json` |
| v8 tables in `reports/v7_results_note.md` (η_E, p_E, placebos, isotropic share, feedback shifts) | all values reproduced to the printed precision | `results/v8_forms.csv`, `v8_forms_N18.csv` |

## 2. Code re-run against the committed outputs

| Run | Result |
|---|---|
| `substrate_toy_model_v7.py --selftest` | passes: Bell MI = 2, local kicks change MI by 7×10⁻¹⁶, kick-energy error 9×10⁻¹⁶, zero response outside the light cone |
| v8 stage A, N = 10–18 | matches `v8_stageA.json` to 4×10⁻¹⁴; same light-cone speeds |
| v7, N = 10, 12, 14, 20 seeds, 3 modes (180 of the 360 runs) | plus and minus kicks, stability, energy density and both legacy statistics identical. The zero-energy kick differs in 48 of 180 runs (see note) |
| v7b, N = 18, seeds 20–23, write-back and random (8 of the 80 replication rows) | identical to `v7c_N18_fresh.csv` (largest difference 1×10⁻¹¹) |
| v8 stage B/C, N = 10 (all 11 α / control rows) | identical to `v8_forms.csv` (largest difference 5×10⁻¹¹) |

Not re-run: v7 at N = 16–20, v7b Run 1, the other 72 replication rows, v8 B/C at N = 12–18, the β scans (several CPU-hours in total).

## 3. Findings

1. **Zero-kick ties (minor, conclusions unchanged).** In `select_kicks`, the zero-energy kick is the candidate whose
   infidelity is closest to the plus kick's. In 48 of the 180 re-run v7 runs, two candidates have exactly the same
   infidelity, and the re-run picked a different one from the committed run (both on the zero-energy target). Only the
   zero-kick columns change. Pooled r_E over N = 10–14 moves from 0.085 to 0.089 (one-way), 0.044 to 0.042 (random)
   and stays −0.015 (write-back), all ± 0.025–0.036. Suggested fix: break ties explicitly (for example by lowest |dE|,
   then candidate index) so results do not depend on floating-point ordering.
2. **v8 "inside the control spread at every N" is slightly overstated (minor, verdict unchanged).** At α = −0.5,
   N = 16, write-back minus the control mean is −0.020 against a control spread of 0.018; at N = 14 it is −0.021, just
   outside the quoted ±0.02. The rule fails anyway because the shift does not grow with N.
3. **Pre-registration coverage.** Written pre-registrations exist for the v7b replication and v8. The v7 main run and
   v7b Run 1 describe their readouts as pre-registered only in the code docstrings, which cannot show when they were
   written.
4. **Still absent:** the full `substrate-toy-model` repository, and the earlier reports cited in `ERRATA.md`.
