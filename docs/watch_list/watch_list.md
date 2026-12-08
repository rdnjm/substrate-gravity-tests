# Experiment watch list for the two open branches

Status as of 3 December 2026. Thresholds are computed in [watchlist_thresholds.py]({{artifact:art_6aedf3b0-3a3b-407c-9045-c488c1a9ac48}}) (output: [watchlist_thresholds_output.txt]({{artifact:art_9c6d79f3-38f7-43cc-af86-a43d3f40d223}})). The full table is [watch_list.csv]({{artifact:art_cc937705-5cb0-4d7c-ae51-f78cf7aa0a34}}). Dates come only from the sources named. Where no source gives a date, the entry is marked *speculative*.

## Bottom line

- **Branch A (classical rendered output).** No experiment with a published date is due to reach the model-independent noise threshold before 2030. MAGIS-100 is due to finish installation at the end of 2027, with early data then and commissioning from 2028. At its design sensitivity it would sit far below both Oppenheim windows in the Janse figure of merit. Whether an atom interferometer's relative acceleration measurement can bound D₂ at all is disputed (Janse et al. question it). That question, not sensitivity, decides whether MAGIS-100 settles anything. The decisive measurement that sidesteps the dispute is an absolute excess-noise measurement between two gravitating masses at the level √S_a ≈ √(4Għ/d³): 5×10⁻¹⁸ m s⁻²/√Hz at 1 mm, or about 1×10⁻²⁰ at 6 cm. One proposal reaches this: the Angeli et al. millikelvin torsion pendulum. It needs Q/T ≈ 2×10¹⁴ K⁻¹ (2×10¹² K⁻¹ with 1 % thermal-noise subtraction), about four orders beyond demonstrated torsion pendulums. No group has announced a date for it.
- **Branch B (information-dependent noise).** The model predicts no rate, so no experiment can settle it. Experiments can only lower the ceiling. Only matter-wave interferometry with heavier, slower particles lowers it materially. Sodium clusters of 1 MDa at 25 m/s, the outlook in the Pedalino et al. preprint, would give 38–180× (undated). A MAQRO-class space interferometer (10⁹–10¹⁰ u for 100 s) would give 10⁸–10⁹× and come within 4–40× of a gravity-strength reference rate (undated proposal). LISA, levitated magnets and calorimetry do not help. A millikelvin pendulum would help only if a fibre-suspended bob counts as an isolated "body", which the body rule does not yet decide.

![Reach of current and planned experiments. (a) Janse figure of merit FOM_D2 = S_a·N against the bands below which the ultra-local discrete (orange) and non-local continuous (blue) Oppenheim windows close. Band widths span the choice of calibration (Janse Eqs. 4–5 vs Oppenheim Eqs. 46–47) and lower bound (Oppenheim's inputs, Janse Eq. 5, Pedalino 2026 inputs). Open markers are relative measurements whose validity as bounds is questioned. Planned values are design or specification numbers, not results. (b) Largest whole-body information-noise rate per atom (D2) allowed by each experiment against localisation length r_c. Force-noise bounds scale as r_c², interferometric ones are flat below the grating period. The orange line is a dimensional gravity-strength reference, not a prediction.]({{artifact:art_4b2729aa-a2f7-4c23-9065-726b1bedaf4b}})

## What has to be reached (step 1, computed)

| Window | Observable | Level that closes it | Where it is now |
|---|---|---|---|
| A1: Oppenheim ultra-local discrete | FOM_D2 = S_a·N (absolute acceleration noise × nuclei) | ≤ 1.0×10⁻¹⁰ – 4.2×10⁻⁸ m² s⁻³ | 0.298 (best direct on Earth); 2.4×10⁻¹¹ (Asenbaum, relative) |
| A2: Oppenheim non-local continuous | same | ≤ 1×10⁻¹⁷ (Oppenheim lower bound) to 3×10⁻¹² (Janse Eq. 5) | same |
| A1/A2 from below | matter-wave coherence | discrete M·τ ≥ 10⁻¹⁶ kg s; non-local M²τ/R ≥ 10⁻²⁴ kg² s m⁻¹ | Pedalino 2026: 1.4×10⁻²³ and 6×10⁻³⁷ |
| A3: any non-entangling classical gravity (CQ if assumed non-entangling) | excess acceleration ASD per mass | √(4Għ/d³): 5.3×10⁻¹⁸ (1 mm), 1.7×10⁻¹⁹ (1 cm), 1.1×10⁻²⁰ (6 cm) m s⁻²/√Hz | LPF 1.2×10⁻¹⁵ per test mass (no nearby source); mg-scale experiments 10⁻⁹–10⁻¹⁰ |
| A4: Layton–Oppenheim CQ form, no entanglement assumption | acceleration ASD of a body of size ℓ | 2.3×10⁻¹⁸ (ℓ = 1 mm) to 7.4×10⁻²¹ (ℓ = 46 mm) | same |
| A5: gravity-mediated entanglement | witness W > 1 | 10⁻¹⁴ kg, 250 µm, 2.5 s, dephasing < 0.03 s⁻¹ | not attempted |
| B: D2 whole body | Λ per atom | none predicted; 10× = 2.7×10⁻⁴, 100× = 2.7×10⁻⁵ s⁻¹ (N·τ ≥ 190 and 1,900 atom s); gravity-strength reference 2.6×10⁻¹³ (N·τ ≈ 2×10¹¹) | 2.73×10⁻³ s⁻¹ (r_c ≪ 133 nm) |
| B: D2 per atom with cutoff f_c | bulk heating | r_c = 100 nm, f_c = 10 GHz: 3.6×10⁻¹² (Lorentzian) / 5.5×10⁻¹⁵ (sharp) W/kg | 10⁻¹¹ W/kg benchmark |

Model dependence:

- A1/A2 rest on Janse's linear FOM scaling. Janse Eq. 5's lower bound (10⁻³⁵) cannot be reproduced from Oppenheim Eq. 47 with any input either paper quotes; those inputs give 10⁻⁴⁰. The non-local threshold therefore spans five orders.
- A3 holds for any Galilean-invariant, time-local model that reproduces Newton on average (Fabiano et al. Eq. 26). It excludes CQ only if CQ cannot entangle, which is disputed (Aziz & Howl, Nature 646, 813, 2025, and replies).
- A4 depends on an unrenormalised cutoff ℓ.
- The PSD convention used is one-sided, as in the repo; Fabiano's two-sided summed form gives the same number for equal masses.
- B depends on r_c and on the body rule.

## Watch list, by expected date

| When | Experiment | Branch | What to look for | Reaches threshold? |
|---|---|---|---|---|
| Done (Jan 2026) | Na-cluster interferometry, Pedalino et al., Nature 649, 866 | B; A (lower bound) | sets today's B ceiling 2.73×10⁻³ s⁻¹/atom | is the current bound |
| Done (2017; 2018/2024) | Asenbaum et al. atom interferometer; LISA Pathfinder | A; B | FOM 2.4×10⁻¹¹ (relative); LPF 1.74 fm s⁻²/√Hz | discrete nominally closed *if* relative measurements count; otherwise no |
| Done (2021–2026) | mg-scale gravity: Westphal 2021, An 2026 (Nat Commun 17, 11425), Agafonova 2026, Manley 2026, Herbst 2026 (preprint, mK) | A | acceleration ASD with mg sources | no: 10⁸–3×10⁹ above A3 in ASD |
| End 2027 (early data), commissioning 2028 | **MAGIS-100** (Fermilab news, 7 Jan 2026) | A | published acceleration-noise spectrum; design 10⁻¹⁴ g/√Hz → FOM ≈ 10⁻²⁰ | nominally yes for A1 and A2; validity disputed |
| ~2035 launch, science after ~2 yr | LISA (ESA factsheet; CNES) | A; B | per-test-mass noise requirement 3 fm s⁻²/√Hz, no better than LPF | no |
| No date (*speculative*) | **mK torsion pendulum** (Angeli et al. proposal) | A | Q/T ≥ 2×10¹² K⁻¹ with 1 % thermal subtraction; no excess heating | yes if built to spec (A3, A1, A2 except Oppenheim's original non-local bound) |
| No date (*speculative*) | QGEM / nanodiamond spin interferometers (white papers 2025, 2026) | A | witness W > 1 at ~10⁻¹⁴ kg; NV coherence now 780 µs vs ~1 s needed | not before pathfinders |
| No date (*speculative*) | Na clusters ≥ 1 MDa at 25 m/s (Pedalino preprint outlook) | B | ≤ 5 % unexplained visibility loss → 1.5×10⁻⁵ s⁻¹/atom | 10–100× marks yes; no predicted rate to test |
| No date (*speculative*) | MAQRO / MAQRO-PF (white paper to UKSA Frontiers 2035) | A (from below); B | interference of 10⁹–10¹⁰ u after 100 s | would lift CQ lower bounds above Janse's upper bounds; B within 4–40× of gravity-strength reference |
| No date found | AION-10 (TDR 2025), MIGA (earlier milestones passed) | A | first acceleration-noise spectra | unknown |
| No date | levitated nanoparticles (delocalisation 73 pm, Rossi 2025); levitated magnets (Fuchs 2024); cryogenic calorimetry | A/B | first nanoparticle fringe; vibration-isolated magnet noise; W/kg | no near-term |

## Check-back calendar

- **2027.** MAGIS-100 installation and first data (end of year). Also check whether a published theory paper resolves Janse's question on relative measurements. This is the event most likely to move branch A's status on paper.
- **2028.** MAGIS-100 commissioning results. Check AION-10 and MIGA for first acceleration-noise spectra (no sourced date). Check the Vienna cluster programme for MDa interference at reduced velocity (no sourced date).
- **2029–2034.** The long-baseline atom-interferometry community roadmap lists construction and commissioning of full-scale interferometers (Balaž et al., arXiv:2503.21366; a roadmap, not a schedule). Watch for any funded millikelvin torsion-pendulum programme with a Q/T target.
- **2035–2037.** LISA launch and first science. Not expected to change either branch.
- **Any year.** QGEM pathfinder results, a MAQRO-PF mission selection, or a predicted Λ from theory. Branch B needs that prediction before any experiment can test it.

## Caveats

- MAGIS-100 FOM values use design sensitivities from the 2021 paper. The atoms per shot (10⁶ initial) come from the paper's mean-field estimate; the 10⁸ for the upgrade is assumed.
- MAQRO numbers are illustrative: the masses and free-fall times come from the white paper; superposition size versus r_c is not modelled.
- The "closing from below" table uses λ = 1/τ. The scenario rows use λ = −ln(1−δ)/τ, as in the repo. The two differ by a factor of ~20 at δ = 5 %.
- Oppenheim's October 2026 blog figure ("about five orders open") was not read and is not used.
- The Hirotani & Matsumura claim that LIGO-class detectors test white-noise CQ was not evaluated here.

## References (retrieved)

Janse et al., PRR 6, 033076 (2024), doi:10.1103/PhysRevResearch.6.033076 · Oppenheim et al., Nat Commun 14, 7910 (2023), doi:10.1038/s41467-023-43348-2 · Fabiano, Fujita, Matsumura & Carney, arXiv:2603.26075 · Angeli et al., arXiv:2501.13030 · Hirotani & Matsumura, arXiv:2603.29230 · Bose et al., PRL 119, 240401 (2017), doi:10.1103/PhysRevLett.119.240401 · Marletto & Vedral, PRL 119, 240402 (2017), doi:10.1103/PhysRevLett.119.240402 · Aziz & Howl, Nature 646, 813 (2025), doi:10.1038/s41586-025-09595-7 · Asenbaum et al., PRL 118, 183602 (2017), doi:10.1103/PhysRevLett.118.183602 · Abe et al. (MAGIS-100), Quantum Sci. Technol. 6, 044003 (2021), doi:10.1088/2058-9565/abf719 · Bongs et al. (AION-10 TDR), arXiv:2508.03491 · Canuel et al. (MIGA), arXiv:2204.12137 · Armano et al., PRL 120, 061101 (2018), doi:10.1103/PhysRevLett.120.061101; PRD 110, 042004 (2024), doi:10.1103/PhysRevD.110.042004 · Colpi et al. (LISA Red Book), arXiv:2402.07571 · Westphal et al., Nature 591, 225 (2021), doi:10.1038/s41586-021-03250-7 · Fuchs et al., Sci. Adv. (2024), doi:10.1126/sciadv.adk2949 · An et al., Nat Commun 17, 11425 (2026), doi:10.1038/s41467-026-78187-4 · Agafonova et al., Commun Phys (2026), doi:10.1038/s42005-026-02514-w · Manley et al., Phys. Rev. Applied (2026), doi:10.1103/mnrd-3bm2 · Herbst et al., arXiv:2611.08619 · Pedalino et al., Nature 649, 866 (2026), doi:10.1038/s41586-025-09917-9; arXiv:2507.21211 · Fein et al., Nat Phys 15, 1242 (2019), doi:10.1038/s41567-019-0663-9 · Homans et al. (MAQRO-PF), arXiv:2512.01777 · Bose et al., arXiv:2509.01586; arXiv:2610.07422 · Rossi et al., PRL 135, 083601 (2025) · Fermilab news, 7 Jan 2026 (MAGIS-100 laser lab) · ESA LISA factsheet; CNES LISA page.

To rerun: extract the repo zip next to the scripts (or set `SGT_REPO` to `substrate-gravity-tests/`). Then run `python watchlist_thresholds.py` and `python make_watchlist_figure.py`.
