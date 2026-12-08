# Causal-set literature check (3 Dec 2026; citations verified against arXiv records 4 Dec)

Question: Lorentz-invariant discreteness (causal sets) is the substrate direction still open after the
preferred-frame grain bounds. What has the literature already measured or tested?

[Updated 3 Dec 2026 to the revised `07_lorentz_bounds/` numbers; the original line quoted a single "≲0.1 l_P" bound.
The preferred-frame bounds are: nearest-neighbour lattice ≲ 0.1 l_P only if ultra-high-energy protons exist (photon
timing alone allows ~10⁻²⁷ m); long-range wiring at α = 3 ≲ 0.17–0.30 l_P; 3 < α < 4 not closed by photon timing (UHECR closes it to ≲ 10⁻⁴–10⁻³ l_P only if protons exist above ~10^20 eV; see `07_lorentz_bounds/uhecr_longrange_note.md`)
(~10²–10⁶ l_P, indicative). The preferred-frame class is closed mainly by the naturalness argument (Collins et al.
2004), so causal sets are the main, not the only, remaining direction.]

## 1. Swerves (momentum diffusion): effectively closed
- Dowker, Henson & Sorkin (gr-qc/0311055): Lorentz-invariant discreteness makes massive particles diffuse in momentum
  space. One parameter k (units GeV^3).
- Dowker, Philpott & Sorkin (0810.5591): full diffusion equation; massless particles get two parameters (diffusion + drift).
- Kaloper & Mattingly (astro-ph/0607485, PRD 74 106001): the cosmic neutrino background must stay cold, so
  k < 1e-61 GeV^3 (for m_nu > 0.01 eV), about 17 orders tighter than earlier lab-gas bounds.
- For scale: (Planck energy)^3 ~ 2e57 GeV^3, so a k set only by the Planck scale would be ~118 orders too big. A
  mass-dependent choice such as m_nu^2 E_Pl ~ 1e-3 GeV^3 (m_nu = 0.01 eV) is still ~58 orders too big (my estimate).
  There is no derived "natural" k, and k may differ between particle species (Philpott thesis 1009.1593).
- Same type of verdict as our 05_information_noise heat-budget exclusion: spontaneous heating kills it unless
  the strength is tuned to almost zero.

## 2. Everpresent Λ: the one live prediction
- Sorkin's heuristic (talk 1990, published 1991; traced to 1987): Λ fluctuates as ~1/sqrt(N), N = spacetime volume in
  Planck units, giving |Λ| ~ 1e-120 Planck units ~ critical density at every epoch. Made before the 1998 discovery of
  acceleration. Claim restated in several later sources: Sorkin's own proceedings (0710.1675), a philosophy-of-physics
  chapter (Wüthrich & Huggett, 2009.02951) and a review (Wallden, 1001.4041).
- Problems: simple spatially uncorrelated version is ruled out by CMB isotropy (Barrow gr-qc/0612128; Zuntz 0711.2904).
  Homogeneous "Model 1" fits supernovae better than LCDM only for a small fraction of random seeds and struggles with
  the CMB unless Λ is suppressed near last scattering (Zwane, Afshordi & Sorkin 1703.06265; Das, Nasiri & Yazdi 2307.13743).
- DESI DR2 (2025) prefers evolving dark energy at roughly 3-4 sigma depending on supernova sample. Causal-set authors
  note the match in spirit (Moradi, Yazdi & Zilhão, 2407.03395, CQG 42, 045017 (2025); this refers to the 2024 DR1
  release). I found no published fit of Everpresent Λ to DESI DR2 BAO (arXiv search re-checked 4 Dec 2026).
- Primary reference for the model: Ahmed, Dodelson, Greene & Sorkin, PRD 69, 103523 (2004), astro-ph/0209274. Model
  details and simulations: Das, Nasiri & Yazdi (I), JCAP 10 (2023) 047, 2304.03819.
- New and unrefereed: Tsilioukas, 2611.06102 (Nov 2026), argues that the zero-mean topological charge assumed by
  Everpresent Λ does not hold in causal sets. If correct, the model's mean Λ is not zero and its derivation changes.
  Read it before building a test on Model 1.

## 3. Causal-set nonlocality: testable in principle, table-top
- Lorentz invariance + discreteness forces a nonlocal d'Alembertian (Sorkin; Belenchia, Benincasa & Liberati 1411.6513).
- The nonlocality scale need not be the Planck length; optomechanical oscillators can bound it
  (Belenchia et al., PRL 116, 161303 (2016), arXiv:1512.02083).

## Bottom line for this project
- Swerves = our noise idea in Lorentz-invariant form; already excluded at any natural strength.
- Everpresent Λ vs DESI DR2 BAO is an open, concrete, doable test (published distances, simple stochastic model).

## Update (4 Dec 2026)
The Everpresent Λ vs DESI DR2 BAO test has now been run (pre-registered): see `../../08_everpresent_lambda/README.md`.
