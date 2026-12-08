# Pseudo-data calibration of the mixed-composition lattice bound (7 Dec 2026)

Pseudo-datasets drawn from the EPOS-LHC fits (spectrum counts Poisson; <Xmax>, sigma(Xmax) Gaussian with the statistical
errors), refitted at log10(a/l_P) = -1.5 .. +0.5 (step 0.1) and without the lattice term. 200 pseudo-datasets per truth:
no lattice ("li"), log10(a0/l_P) = -0.5, -0.4, -0.3. Seeds and truths are fixed in `12_toys.py`; the exact pseudo-data
are in `pseudo_data.npz`.

| folder / file | content |
|---|---|
| `d50_gpu/` | **Results quoted in the paper.** Refits over the combinations with real-data dD < 50 (5885 of 57 750; `combos_d50.*`), GPU (`14_gpu_fit.py`). `toys.csv` = minimum deviance per (truth, pseudo-dataset, grain size); summaries from `13_toys_analyse.py`. |
| `full_check/` | Pseudo-datasets 0-19 of each truth refitted with all 57 750 combinations: identical to `d50_gpu` (max difference 4e-12). |
| `d10_cpu/`, `d10_gpu/` | First pass with the narrower dD < 10 set (806 combinations), CPU and GPU. **Superseded**: this set misses the best source model in some pseudo-datasets. Kept for the record; CPU and GPU agree to 0.03 in D and 2e-4 in the crossings. |
| `gpu_benchmark/` | GPU fitter vs the CPU fitter: real data (all 5885 combinations) and 20 paired pseudo-datasets. |
| `toys_calibration_final.csv` | P(t >= 3.84), P(q >= 3.84), 95th percentiles (bootstrap 68 % intervals) per truth, from `d50_gpu`. |
| `toys_model_set_comparison.csv` | Summary statistics for cpu_d10, gpu_d10, gpu_d50. |
| `real_profile_EPOS.csv` | Real-data EPOS-LHC profile (from `results_mixed/`). |

Results (d50_gpu): expected crossing without a lattice, median -0.54, 68 % range -0.66 .. -0.46, 95 % range -0.84 .. +0.10;
observed -0.44 at the 87th percentile. P(t >= 3.84) = 7.5 +- 1.9 %, 5.0 +- 1.5 %, 3.0 +- 1.2 % at a0 = -0.5, -0.4, -0.3.
Calibrated thresholds 3.31-4.29 put the crossing at -0.46 .. -0.43. Figure: `figures/uhecr_lattice_toys_calibration.png`.

Reproduce (combos_d50.* can be rebuilt with `12_toys.py prep` from the CRPropa exports, which are not included):

    python 14_gpu_fit.py run --out results_toys --dmax-sub 50 --hyp li --ntoy 200 --data results_toys/pseudo_data.npz --tag gpu_d50_li
    python 13_toys_analyse.py --toys <toys.csv> --profile results_toys/real_profile_EPOS.csv --out <dir>

`14_gpu_fit.py` and `12_toys.py` expect `combos.csv`/`combos.npz` in the --out folder: copy or rename `combos_d50.*` there.
`14_gpu_fit.py` needs PyTorch (CUDA optional; it falls back to the CPU). It was run with PyTorch 2.14.1 + CUDA 12.6 on an
RTX 3070 Ti in float64: about 1.2-2.5 ms per fit, vs about 140 ms per fit for the CPU fitter on one core.
