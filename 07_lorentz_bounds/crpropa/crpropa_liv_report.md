# CRPropa propagation for the parton-composite lattice: UHECR bounds on the grain size

> **Revised later on 5 Dec 2026** (`crpropa_followup_report.md`, CHANGES P5-23/P5-24): the bounds below use the γγ → e⁺e⁻ threshold at an even e⁺e⁻ split. With the exact (uneven-split) threshold they are 0.5–0.7 dex weaker: pure protons a ≲ 10^−3.4 l_P, pure iron ≲ 10^−2.6. They also depend on the source cutoff and on S_γ > S_e.


Run 4–5 Dec 2026 on the user's PC (WSL2 Ubuntu 22.04, Ryzen 7 5700X 8 cores / 16 threads, 23 GB) over SSH.
CRPropa 3.3.1 (conda channel `crpropa`), Python 3.11.18, numpy 2.4.6, scipy 1.17.1.

## 1. What was run
- **Model.** n = 2 lattice dispersion E = p + m²/2p − (ξ/2) S_X p³, ξ = (a/l_P)²/(12 M_P²). S_X are the Gagnon & Moore 2004 Table II totals.
- **Emission channels** (thresholds at a = l_P, all scaling as (a/l_P)^−1/2):
  - N → Nπ at 10^19.674 eV;
  - N → Nγ at 10^19.038 eV;
  - N → N e⁺e⁻ at 10^19.046 eV;
  - e → eγ at 10^18.044 eV.
- **Variants.** `all` (all four channels), `all_ee_half` (half of the photon-regime emissions go to e⁺e⁻), and `handoff` (pion emission only, as in `crpropa_handoff.md`).
- **Propagation.** CRPropa 1D Lorentz-invariant propagation of p, He, N, Si and Fe, with:
  - flat-in-log E injection from 10¹⁸ eV to Z·10^22.3 eV;
  - sources uniform in light-travel distance, from 1 to 300 Mpc and from 300 Mpc to z = 3;
  - photopion production, Bethe–Heitler pair production and photodisintegration on the CMB and IRB_Gilmore12, plus nuclear decay;
  - photons recorded where they are created.
- **Statistics.** 3.0 × 10⁶ primaries in 120 chunks: p and He 2 × 200 k, N and Fe 2 × 300 k, Si 2 × 500 k. Total 52.1 core-hours, 3 h 54 min on 14 processes. No errors. 942 MB of raw output stays on the PC in `~/crpropa_kit/out`.
- **Where the lattice effect enters.** Every threshold depends only on energy, and propagation only lowers energies, so emission happens only at injection. It is applied in post-processing:
  - a nucleus with E0/A above threshold is split into A nucleons;
  - each nucleon cools instantly, every emission taken at its threshold momentum fraction;
  - the cooled nucleons are reweighted onto the proton run;
  - source photons are propagated with the kit's attenuation tables. These use the Breit–Wheeler cross section at s − Δ, with Δ = ξE⁴(S_γ − S_e/4), on the CMB plus URB_Protheroe96 plus IRB_Gilmore12.
- **Scan.** log10(a/l_P) from −6.5 to 3.0 in steps of 0.1. It covers the six source models of `uhecr_longrange_bounds.py` (rigidity cutoff Z·E_cut for nuclei), fp = 1 and 0.1, and the Auger energy scale nominal and ±14 %.

## 2. Validation
| check | result |
|---|---|
| Thresholds recomputed against stored values | agree to 10⁻⁴ dex |
| Instant-cooling energy bookkeeping | closes to 10⁻¹² |
| Pair-production rate vs independent quadrature | within 0.3 % (with and without the LIV shift) |
| Reweighting vs brute-force Monte Carlo (lossless mock) | hadrons within 0.7–3.3 %, photon totals within 1.3 % |
| CRPropa CMB vs analytic blackbody | ratio 1.0000 |
| Kit photon survival vs CRPropa `EMPairProduction` (12 points, 10¹⁹–10²¹ eV, 3–100 Mpc, 20 000 photons each) | all within the preset tolerance (5 % + 3σ). Over the 8 points with survival > 10⁻³ the kit/CRPropa difference is −7.1 % to +2.3 %. At the high-statistics points the kit survival is lower by 1.3–5.2 % (up to 4.8σ at 10¹⁹ eV, 3 Mpc). The kit therefore attenuates slightly more than CRPropa, which errs toward weaker (conservative) photon bounds. |
| LI cosmogenic photons, pure protons (main model) | 4 %, 15 %, 13 % of the Auger limits above 10/20/40 EeV (not excluded) |
| MC statistics: bootstrap (10 replicas) spread of the bounds | ≤ 0.02 dex |

## 3. Results
The quoted bound is the **persistent** bound: the lowest grid value of log10(a/l_P) above which every grid point is excluded. Smaller a is allowed.
- **Combined** = spectrum TS ≥ 3.84, OR photon flux above an Auger SD limit (attenuation only), OR no flux left in the 10^19.65 eV reference bin.
- **Main** = γ 2.4, E_cut Z·10^21.5 eV, no source evolution, nominal energy scale.
- **Range** = strongest .. weakest over the six source models × three energy scales. "open" means at least one combination leaves an allowed region at the top of the grid.

| species (share fp of the 10^19.65 eV bin) | all channels: combined | pion only*: combined | all: spectrum only | pion only*: spectrum only |
|---|---|---|---|---|
| p (100 %) | −4.0 (−4.5 .. −3.1) | −3.2 (−3.8 .. −2.3) | −2.5 (−2.6 .. −2.3) | −1.5 (−1.8 .. −1.1) |
| p (10 %) | −3.2 (−3.6 .. −2.6) | −2.2 (−3.1 .. −1.6) | −1.5 (−1.7 .. open) | −0.2 (−0.4 .. open) |
| He (100 %) | −3.9 (−4.3 .. −2.9) | −3.1 (−3.6 .. −1.9) | −2.4 (−2.6 .. −2.2) | −1.4 (−1.8 .. −1.0) |
| He (10 %) | −3.2 (−3.6 .. −2.5) | −2.2 (−3.0 .. −1.3) | −0.3 (−0.6 .. open) | +1.0 (+0.7 .. open) |
| N (100 %) | −3.9 (−4.3 .. −2.8) | −3.0 (−3.6 .. −1.8) | −2.2 (−3.5 .. −1.8) | −1.0 (−1.3 .. −0.6) |
| N (10 %) | −3.2 (−3.7 .. −2.4) | −2.2 (−3.0 .. −1.2) | none (+0.9 .. open) | none (+2.2 .. open) |
| Si (100 %) | −3.6 (−4.2 .. −2.6) | −2.7 (−3.4 .. −1.5) | +0.7 (+0.5 .. +0.9) | +2.0 (+1.8 .. +2.1) |
| Si (10 %) | −2.8 (−3.5 .. −2.1) | −1.7 (−2.7 .. −0.6) | +1.6 (+1.4 .. open) | +2.8 (+2.7 .. open) |
| Fe (100 %) | −3.2 (−3.9 .. −2.4) | −2.2 (−3.1 .. −1.1) | +1.0 (+0.9 .. +1.1) | +2.3 (+2.2 .. +2.4) |
| Fe (10 %) | −2.4 (−3.2 .. +1.9) | −1.0 (−2.2 .. open) | +1.9 (+1.7 .. +2.2) | none (+2.9 .. open) |

*Pion-only columns: CRPropa with Lorentz-invariant photopion production, so not the full pion-only model (caveat 4). For pion-only spectrum bounds use the semi-analytic `parton_vc_check.py`.

Full tables: [bounds.csv](results/bounds.csv) (every model and energy scale, with first-crossing and persistent values), [scan.csv.gz](results/scan.csv.gz) (every grid point), [crpropa_liv_bounds_table.csv](results/crpropa_liv_bounds_table.csv) (this table) and [summary.md](results/summary.md). Code: [the run kit in this folder](README_RUN.md).

![Bounds on the lattice grain size](../../figures/uhecr_lattice_crpropa_bounds.png)

*Figure.* (a) Pure protons, main source model: photon flux over the Auger SD limit (solid) and spectrum TS/3.84 (dashed) vs grain size, for all four channels (blue) and pion emission only (grey); a curve above 1 means excluded. The photon curves stop where no flux is left in the reference bin. (b) Combined bounds per injected species and share fp of the 10^19.65 eV bin: dot = main model, bar = range over six source models × three energy scales, arrow = open at the weak end. (c) The same for the spectrum criterion alone, with the semi-analytic values from the handoff (×; bar = 10 % proton window).

### What the numbers show
1. **The photon limit sets every combined bound.** Lattice cooling at the source turns nucleon energy into UHE photons. Above about 10^-4 l_P (protons, main model), the photon flux from that cooling exceeds the Auger SD limits. For all species and fp, the combined bound equals the photon bound on the main model.
2. **Relative to the CRPropa pion-only variant, the extra channels tighten every bound by 0.8–1.4 dex** (that variant omits the GZK suppression, caveat 4). For example, pure protons go from −3.2 (pion only) to −4.0 (all channels), and the spectrum-only bound from −1.5 to −2.5. This is close to the threshold-rescaling estimate of 1.27 dex. Splitting the photon regime half into e⁺e⁻ (`all_ee_half`) changes no main combined bound (difference 0.0 on the 0.1 grid).
3. **Spectrum-only, pion-only results compared with the semi-analytic values from the handoff:**
   - **Nuclei:** Fe 100 %, +2.3 (+2.2 .. +2.4) against 10^2.64 from the handoff. CRPropa is about 0.3 dex stronger.
   - **10 % protons:** −0.2 (strongest −0.4; open at the weak end, because two energy-scale settings leave no bound) against −1.8 .. −0.85 (0.016–0.14 l_P) from the handoff. CRPropa is weaker than the whole semi-analytic window, by 0.65 dex at its weak end for the main model.
   - **Pure protons:** −1.5 (−1.8 .. −1.1) against 10^−2.1. CRPropa is weaker by 0.3–1.0 dex.

   For the two proton cases the main reason is identified (caveat 4): the semi-analytic scan includes the lattice suppression of GZK losses below the pion threshold, while the CRPropa `handoff` variant uses Lorentz-invariant photopion production. The criteria also differ (semi-analytic: TS ≥ 2.71 plus E½ and deviance tests; here TS ≥ 3.84). For the pion-only model the semi-analytic values remain the reference. For iron, the semi-analytic value is a threshold argument (Auger's 10^20.1 eV events must lie below 56·p_VC) and CRPropa's spectrum fit is slightly stronger.
   The v7 scripts (`parton_vc_check.py`, `vc_photons_nuclei.py`) model pion emission only. N → Nγ and N → Ne⁺e⁻, which open first, are not included there.
4. **Where no flux reaches the reference bin**, the species cannot supply the 10^19.65 eV bin and is counted as excluded. For pure protons with all channels this happens from log a ≥ −1.1.

## 4. Caveats (in order of how much they could move the numbers)
1. **The photon bounds depend on sources injecting nucleons above the emission threshold.** The source models with a softer spectrum (γ 2.7) or a lower cutoff (10^20.5 eV) give the weak ends of the ranges. For Fe (10 %, all channels) one combination (γ 2.7, energy scale ≥ nominal) leaves an allowed window up to +1.9.
2. **The photon attenuation with the lattice term is a model prescription.** The cross section is Breit–Wheeler evaluated at s − Δ. It was validated against CRPropa only in the Lorentz-invariant limit. In this prescription, moderate LIV increases attenuation near the shifted threshold before suppressing it. The regeneration upper bracket (`gam_regen`) gives main-model bounds 0.3–0.7 dex stronger (all channels) and 0.0–1.0 dex stronger (pion only) than attenuation alone; the quoted numbers use attenuation only.
3. **Energy bookkeeping above threshold is order-of-magnitude.** Every emission is taken at the threshold momentum fraction; the true above-threshold spectrum is not modelled.
4. **The lattice shift of the photopion (GZK) threshold during propagation is neglected (CRPropa photopion is Lorentz invariant).** `parton_vc_check.py` [4] (v7) computes this shift for the same model:
   - **All channels:** protons exist only below the photon-emission threshold E_γ. For log g = −2 (E_γ = 10^20.04 eV), the repository's loss lengths are 2.20 × 10³ vs 2.16 × 10³ Mpc at 10^19.75 eV, and 182 vs 164 Mpc at 10²⁰ eV (+2 % and +11 %). For log g = −1 (E_γ = 10^19.54 eV), at 10^19.5 eV the loss length is 2.4 × 10⁵ vs 1.7 × 10⁵ Mpc, already far beyond the horizon. The neglected effect is therefore ≤ ~10 % wherever photopion losses matter. It slightly weakens GZK losses just below threshold, so the all-channel spectrum bounds are, if anything, slightly conservative.
   - **Pion only (`handoff` variant):** protons survive up to the pion threshold, 10^0.64 above E_γ. There the shift is large: at log g = −1 the repository finds 9.7 × 10⁶ Mpc at 10²⁰ eV instead of 164 Mpc, so GZK losses are switched off. The CRPropa `handoff` variant does not include this. **It is therefore not a faithful version of the pion-only model**, and the semi-analytic scan (`parton_vc_check.py`, which includes the shift) remains the reference for pion-only spectrum bounds. This is the most likely main cause of the proton differences in §3 item 3: the semi-analytic 'no VC' scheme excludes pure protons from log g = −2.22 through the GZK-suppression excess alone.
   - Bethe–Heitler: the electrons carry ~m_e/m_p of the energy, so the lattice shift there is far smaller.
5. **Nuclei above threshold are split into nucleons.** Coherent emission by whole nuclei is not modelled.
6. **The spectrum criterion follows `uhecr_longrange_bounds.py`.** It is the Poisson likelihood of Auger bins ≥ 10^19.75 eV relative to the Lorentz-invariant spectrum of the same source model, assumed to fit. Here it counts deficits as well as excesses. Normalisation at the 10^19.65 eV bin means the lower-energy spectrum is not used; a model needing a large luminosity increase could also be tested there.
7. **Photon-fraction limits:** the paper's quoted fractions (1.6/1.2/3.2 %) are about twice its flux limits divided by the Table VI integral flux (0.77/0.48/1.65 %). The paper normalises to the CR flux of its ref. [52]. The cause of the factor of two was not established here (that reference was not checked). The `frac` criterion is therefore the more lenient one, and it is not used in the combined bound.

## 5. CHANGES rows added to the repository (v8)
| ID | Area | Old | New | Reason |
|---|---|---|---|---|
| P5-22 | `07_lorentz_bounds/crpropa/liv_physics.py` (thresholds), `README.md` §6, `uhecr_longrange_note.md` §5 | P5-19/P5-20: pion emission (10^19.674 (a/l_P)^−1/2 eV) treated as the first vacuum-emission channel | The same Gagnon & Moore Table II gives photons 76.9 % and electrons 71.6 %, about 140× the proton's 0.546 %. Protons are then faster than photons at high energy, so N → Nγ (threshold 10^19.038 (a/l_P)^−1/2 eV, photon share 0.674) and N → Ne⁺e⁻ (10^19.046) open 0.64 dex below pion emission, and electrons emit e → eγ above 10^18.044. G&M Sec. V C use these channels for this case. Rescaling the thresholds alone would tighten the P5-19 proton bounds by ~1.27 dex; the full result is P5-21 | Review of crpropa_handoff.md |
| P5-21 | `07_lorentz_bounds/crpropa/` (new: run kit, `results/`, `crpropa_liv_report.md`), `figures/uhecr_lattice_crpropa_bounds.png`, `uhecr_longrange_note.md` §5, `07_lorentz_bounds/README.md` row, `README.md` §6 lattice bullet and status row, outline §7c | P5-19/P5-20: semi-analytic, pion emission only; pure protons a ≲ 10^−2.1 l_P, 10 % protons ≲ 10^−1.8 l_P (photons), nuclei ≲ 10^2.6 l_P | Full 1D propagation with CRPropa 3.3.1 (p, He, N, Si, Fe; 3.0 M primaries; 52 core-h) with all four vacuum-emission channels (see P5-22), applied at injection, and Auger spectrum (PRD 102 062005 Table VI) plus SD photon limits (arXiv:2209.05926). Persistent bounds, main source model (range over six source models × ±14 % energy scale): pure protons a ≲ 10^−4.0 l_P (−4.5 .. −3.1); 10 % protons ≲ 10^−3.2 (−3.6 .. −2.6); pure iron ≲ 10^−3.2 (−3.9 .. −2.4); 10 % iron ≲ 10^−2.4 (−3.2 .. +1.9). The photon limit sets every bound. Assumes sources inject nucleons above threshold, and pair production as Breit–Wheeler at s − Δ (validated against CRPropa only in the LI limit). The photopion lattice shift is neglected (≤ ~10 % on loss lengths below the photon threshold, per `parton_vc_check.py` [4]); for that reason the CRPropa pion-only variant is not used as a replacement for P5-19 | User follow-up (CRPropa run) |
