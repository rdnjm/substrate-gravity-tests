# CRPropa run kit: lattice UHECR bounds with all four vacuum-emission channels

This kit replaces the semi-analytic estimates in `07_lorentz_bounds/` with full 1D CRPropa propagation.
It runs inside WSL2 Ubuntu on your PC. The steps are listed below; each is one command and writes a log to `logs/`.

## What is computed, and the approximations

- **Model.** The n = 2 parton-composite lattice: E = p + m²/2p − (ξ/2) S_X p³ with ξ = (a/l_P)²/(12 M_P²) and S_X from Gagnon & Moore 2004, Table II. With this normalisation p_VC = 10^19.674 (a/l_P)^−1/2 eV, as in the handoff.
- **Channels, each switchable** (`kit_config.CHANNELS` and `CHANNEL_VARIANTS`). Thresholds are given as log10(E/eV) at a = l_P, recomputed by `tests/test_liv_physics.py`:
  - N → Nπ: 19.674. π⁰ : π± = 1 : 2, and the pion takes y = 0.891.
  - N → Nγ: 19.038, with y = 0.674.
  - N → N e⁺e⁻: 19.046. Its branching where N → Nγ is also open is `ee_branch`, default 0, because single-photon emission is lower order in α.
  - e → eγ: 18.044, with y = 0.988.
  - The variant `handoff` uses pion emission only, as in the handoff, so the effect of the other channels is visible directly.
- **Where the LIV acts.** All thresholds depend only on energy, and propagation only lowers energies. Vacuum emission can therefore occur only at injection: for a nucleus, when E0/A is above threshold. CRPropa therefore runs **Lorentz-invariant** propagation once per species, and `05_analyse.py` applies the LIV at the source:
  - A nucleus above threshold is split into A nucleons (per-nucleon superposition).
  - Each nucleon is cooled instantly to below threshold. Gagnon & Moore treat above-threshold emission as fast on astrophysical scales.
  - The cooled nucleons are propagated by reweighting the proton run, and the emitted photons by the optical-depth tables.
  - This makes the whole grain-size scan (71 points, −4.0 to 3.0) a post-processing step.
- **Photons.**
  - The pair-production threshold is shifted by Δ = ξ E⁴ (S_γ − S_e/4), and the cross section is Breit–Wheeler at s − Δ.
  - Backgrounds: CMB (analytic), URB_Protheroe96 and IRB_Gilmore12, the last two exported from CRPropa.
  - Two cases are reported: attenuation only (lower bracket), and a regeneration upper bracket in which a pair whose leading electron lies above the e → eγ threshold regenerates the photon at full energy.
  - The Lorentz-invariant limit is checked against CRPropa's own photon propagation (step 2b).
- **Neglected.**
  1. LIV shifts of the photopion and Bethe–Heitler thresholds during propagation (a few per cent just below the emission threshold).
  2. SOPHIA secondaries keep Lorentz-invariant kinematics.
  3. The above-threshold emission spectrum: every emission is taken at the threshold fraction.
  4. Coherent emission by whole nuclei.
  5. Electron synchrotron and inverse-Compton products.
  6. Double and triplet pair production.

## Testing done before release (on Windows, without CRPropa)
- `tests/test_liv_physics.py` checks the following:
  - the four thresholds and y fractions are recomputed and match the stored values;
  - p_VC reproduces 10^19.674;
  - cooling conserves energy to 1e-12;
  - the pair-production rate agrees with an independent quadrature to within 0.3 %, with and without LIV;
  - the LI CMB attenuation length at 2e15 eV is 7.05 kpc.
- `tests/test_reweighting.py` runs lossless mock propagation with zero optical depth through `05_analyse.py`, and compares the result with a brute-force Monte Carlo. Hadron spectra agree to within 0.7–3.3 % (median per configuration), and photon totals to within 1.3 %, for p and Fe with the `all` and `handoff` variants.
- The full pipeline, including figures and summary, was run on toy mock outputs written in CRPropa's exact TextOutput format.
- **Not testable here: everything that calls CRPropa** (`01_export_fields.py`, `02_run_crpropa.py`, `03_em_validate.py`). The API calls were checked against the CRPropa source code on GitHub (master). The stages `smoke`, `emvalidate` and `bench` are the first real runs of this code, so check their output before starting production.

## Steps (inside WSL; copy this folder to e.g. ~/crpropa_kit first)

| step | command | time (estimate) |
|---|---|---|
| 0 setup | `bash 00_setup_wsl.sh 2>&1 \| tee logs/00_setup.log` | 5–15 min |
| 0b self-test | `bash run_all.sh selftest` (both must print ALL OK) | 2 min |
| 1 fields | `bash run_all.sh fields` | < 1 min |
| 2 EM tables | `bash run_all.sh emtables` | 5–15 min |
| 2b EM check | `bash run_all.sh emvalidate` (must print PASSED) | 10–30 min |
| 3 smoke test | `bash run_all.sh smoke`: send me its output before going on | 2–10 min |
| 3a benchmark | `bash run_all.sh bench` | 10–30 min |
| 3b plan | `HOURS=8 CORES=14 bash run_all.sh plan` | seconds |
| 3c production | `CORES=14 bash run_all.sh run` (resumable) | the HOURS you chose |
| 4 analysis | `bash run_all.sh analyse` | minutes |
| 5 pack | `bash run_all.sh pack` and upload `results_pack.tar.gz` | |

Keep the PC awake during step 3c. Interrupted chunks rerun when step 3c is started again, and finished chunks are skipped.
The WSL default memory cap is half the system RAM (about 24 GiB here), which is enough. Use `CORES` = physical cores − 2.

Stop and report back if any of these happen:
- the CMB convention check fails in step 1;
- step 2b prints FAILED;
- `logs/06_run_errors.log` is not empty after step 3c.

## Data used (in `data/`)
- Auger SD spectrum, PRD 102, 062005 (2020), Table VI (arXiv:2008.06486).
- Auger SD photon limits, arXiv:2209.05926, Table 1 (α = 1, 2, 3) and the photon-fraction limits for α = 2.
  The paper's flux limits divided by the Table VI integral flux give 0.77/0.48/1.65 %, about half the paper's fraction limits. The paper normalises its fractions to the cosmic-ray flux of its ref. [52]; the cause of the factor of two was not established. `gam` (the absolute flux limit) is the primary photon criterion; `frac` is reported but is more lenient.

## Follow-up analyses (5 Dec 2026)

After `run_all.sh`: `bash run_followup.sh` builds `em_tables_asym.npz` and `em_tables_li.npz` (`em_tables.py --pair asym|li`) and runs four analyses with `--no-report`: `results_pair_asym`, `results_pair_li` (six standard models), `results_cut_sym`, `results_cut_asym` (45 models of `cutoff_sources.json`, energy scale 1). Each cutoff scan peaks at about 13 GB: on 24 GB run them one at a time (the parallel script ran out of memory on the first attempt). Figure: `python make_followup_figure.py --fu <dir with the renamed bounds_*.csv and scan_*.csv.gz>`.

## Spectrum viability (5 Dec 2026, evening)

`python 06_li_spectra.py --runs out --out li_spectra.npz --sources-json cutoff_sources.json` (about 5 min), then `python 07_viability.py --li li_spectra.npz --out results_followup/viability.csv` and `python 08_viable_bounds.py`.

## Mixed-composition fit (6 Dec 2026)

`python 09_mixed_export.py --runs out --em em_tables_asym.npz --out mixed_export_asym.npz` (coarse grid; add `--gammas=-0.5,2.0,0.1 --logrs=18.3,19.5,0.05` for the fine grid), then `python 10_mixed_fit.py --export mixed_export_asym.npz --out fit_EPOS --hadronic EPOS-LHC` (options `--lo 19.0`, `--no-sigma`, `--xshift ±1`, `--ia` grain indices). Test: `python tests/test_mixed_export.py`.
