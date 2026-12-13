# Is gravity rendered from an information substrate? A record of testing the idea

This repository documents an amateur research project (October 2026) that took a speculative idea seriously enough to try
to break it. The idea: **gravity is the rendered output of an underlying information layer (the "substrate"), the way an
image is rendered from data.** Each version of the idea was turned into a toy model or compared against published
experimental limits, with decision rules written down before the runs where possible.

**Short answer: every thread that could be simulated ended in known physics.** Two branches remain open, and both can
only be decided by experiment: *if the substrate renders spacetime as something classical, gravity should not be able to
entangle two masses;* and *if rendering costs depend on the information carried by whole objects, equal-mass objects of different internal
structure should decohere differently* (section 4; *white* per-atom noise is already excluded by heat budgets, but
per-atom noise with a high-frequency cutoff is not).

This is not a claim of discovery. It is an honest record, including the bugs, the retracted claims and the tests that
failed as worded. That is the main reason to publish it.

---

## Contents

| Folder | What it holds |
|---|---|
| [`01_rendering_toy_models/`](01_rendering_toy_models) | Qubit toy models of "one-way" vs "write-back" rendering (v1–v6), 14- and 18-qubit scaling runs; `v7_v8/` holds the corrected v7, v7b and v8 models, their outputs and pre-registrations |
| [`02_entanglement_equilibrium/`](02_entanglement_equilibrium) | Jacobson-style entanglement first law on a critical Ising chain; `long_range/` holds the follow-up runs (non-local couplings, prism test, decomposition) |
| [`03_classical_gravity/`](03_classical_gravity) | BMV toy test (can gravity entangle two masses?), and the coloured-noise tests |
| [`04_hfs_checks/`](04_hfs_checks) | Probe-position and system-size checks of the earlier Hologram-First Substrate (HFS) program |
| [`05_information_noise/`](05_information_noise) | Bounds and experiment forecasts for decoherence that tracks information content rather than mass |
| [`06_derivation/`](06_derivation) | Derivation programme: fixing the information-noise commitments from classical-quantum coupling (stage 1; stage 2 fixes Λ in the separate-field route) |
| [`08_everpresent_lambda/`](08_everpresent_lambda) | Pre-registered test of causal-set Everpresent Λ against DESI DR2 BAO |
| [`07_lorentz_bounds/`](07_lorentz_bounds) | Largest allowed substrate grain size from published Lorentz-violation bounds (photons, neutrinos, cosmic rays) |
| [`docs/preregistrations/`](docs/preregistrations) | Decision rules, written before the runs they govern, with deviations logged |
| [`docs/reports/`](docs/reports) | Original research plan, causal-set literature check (3 Dec), information-noise decision memo (7 Nov), write-up outline |
| [`CHANGES.md`](CHANGES.md) | Every edit made after the review of 3 Dec 2026, with the review finding it answers |
| [`docs/watch_list/`](docs/watch_list) | Experiments that would decide the two open branches: required levels, current status, expected dates (3 Dec) |
| [`figures/`](figures) | Plots produced by the scripts |

Requirements: Python 3 with `numpy` (≥ 2.0; `08_everpresent_lambda` uses `np.trapezoid`), `scipy`, `matplotlib`,
`pandas` (all `long_range/` scripts and `hfs_summarise.py`) and `mpmath` (`07_lorentz_bounds/longrange_dispersion.py`).
Every script runs on a laptop (`substrate_toy_model_v6.py` additionally needs `quimb` and was never run). Several
runners use `multiprocessing.Pool`, which fails in some sandboxed Windows environments (named pipes denied); the
reviewers of 3 Dec 2026 ran the same job functions serially or with threads, with unchanged numerics.

Large result files (over 1 MB; the CRPropa scans and fits in `07_lorentz_bounds/` and the χ² grids in
`08_everpresent_lambda/`) are not in git. They are archived on Zenodo at
[doi:10.5281/zenodo.24983326](https://doi.org/10.5281/zenodo.24983326), with the folder each file belongs in.

---

## The idea, and the vocabulary used here

- **Gravity** means the observable force: it bends spacetime, carries energy, and agrees with Einstein's equations.
- **Substrate** means the hypothesised informational structure underneath, from which spacetime would be "rendered".
- **Entanglement** is treated as the first visible trace of the substrate, not the substrate itself.
- Two rendering modes were considered: **one-way** (the substrate evolves on its own; geometry is pure output) and
  **write-back** (the rendered geometry feeds back into how the substrate evolves).
- A testable version needs a **correction term**: `G_μν + ε C_μν[ρ] = 8πG T_μν`. The question throughout is whether any
  version of the idea produces a C that standard physics does not.

Background reading: Wheeler (1989); Jacobson, gr-qc/9504004; Verlinde, arXiv:1001.0785; Van Raamsdonk, arXiv:1005.3035;
Cao, Carroll & Michalakis, arXiv:1606.08444.

---

## Results by thread

### 1. Rendering toy models: one-way vs write-back (closed)

Qubits evolve under two-qubit gates; distances come from mutual information; in write-back mode the current geometry decides
which qubits interact next. An energy "kick" tests whether the response looks gravity-like.

- **v1–v4** removed artefacts one at a time: write-back initially froze into fixed pairs (100 % pair repetition), random
  unitaries were replaced by Ising dynamics, and the energy kick was calibrated. They did not remove the timing bug
  described next: v3, v4 and the 14/18-qubit runs (`run_14.py`, `run_18.py`) have it too.
- **v5 reported a "gravity-like locality" (correlation ≈ −0.7). That was a bug.** It compared the kicked state *after*
  three evolution steps with the geometry *before* them, so the statistic measured ordinary evolution and appears with no
  kick at all (r = 0.9987 with the no-kick value across 360 runs, `v7_v8/results/v7_own_runs.csv`; the review of
  3 Dec 2026 confirmed the effect with the committed v3–v5 code: no-kick statistic −0.87 one-way and −0.75 write-back,
  5 seeds × 8 distances, provisional). See Corrections below.
- **Corrected follow-ups (v7, v7b, v8; [`01_rendering_toy_models/v7_v8/`](01_rendering_toy_models/v7_v8), added 4 Dec
  2026 and checked in [`v7_v8/VERIFICATION.md`](01_rendering_toy_models/v7_v8/VERIFICATION.md)):** across three model
  settings and three tests, write-back behaves like a geometry-blind random-pairing control.
  - v7 (360 runs, N = 10–20): no readout separates write-back from random pairing by more than 2.6 SE at any N
    (largest: energy specificity at N = 14, z = −2.6). The large write-back vs one-way gaps (stability z up to 20) come
    from non-local gates heating the state, since random pairing shows them too.
  - v7b (Run 1) and its pre-registered replication: a write-back − random gap of +0.22 ± 0.07 at N = 18 (seeds 0–19) did
    not replicate on fresh seeds 20–59 (−0.04 ± 0.06, 35 pairs). Not confirmed; the planned N = 20 run was stopped
    because it could not change the decision.
  - v8 (exact ground state, pre-registered): reproduces known physics (energy to 4×10⁻¹⁴ of the free-fermion value,
    central charge c = 0.502–0.503 at h = J, light-cone speed 1.8–2.0 against 2). Coupling feedback shifts the energy
    alignment by +0.20 to +0.23, but shuffled-bond controls give the same shift, and it does not grow with N. Neither
    pre-registered rule (energy coupling, mode effect) is met.
- 14- and 18-qubit runs showed no consistent trend between modes in stability (0.175 / 0.141 at N = 14, 0.115 / 0.134
  at N = 18, two seeds each). Their locality statistic has the v5 timing artefact and is uninterpretable.

**Conclusion:** no observable distinguishes one-way from write-back rendering in this class of toy model. The
evidence is the v7/v7b/v8 random-pairing and shuffled-bond controls; the legacy v1–v5 and 14/18-qubit runs only show no
consistent mode gap. Limits: exact simulation to N = 20 (v7) and N = 18 (v8), small kicks, an integrable model in v8,
and mutual-information geometry only.

### 2. Entanglement equilibrium, the route to a correction term (closed)

Jacobson's argument derives Einstein's equations from the entanglement first law, δS = δ⟨K⟩, holding with a *local,
geometric* modular Hamiltonian. Any mismatch is where C would live. Model: critical transverse-field Ising chain, solved
exactly as free fermions (hundreds of sites).

- Benchmarks pass: free-fermion results match exact spin diagonalisation to ~10⁻¹⁴, c = 0.490 on the open chain
  (pre-registered B2, |c − 0.5| < 0.02) and 0.500 on a ring, the exact first
  law holds to ~10⁻⁸, and relative entropy scales as ε² (slope 1.993).
- Three probe designs failed before a clean test was found, each logged before rerunning: a unitary kick (not a
  first-order test), a field-only bump (it adds the Ising energy operator, not energy density), and an open chain (finite-size
  errors growing as (ℓ/N)²).
- **Final result (metric bump on a ring):** the geometric first law holds to 4×10⁻⁴ at ℓ = 8 and to about 10⁻⁵ at
  ℓ = 48. The residual falls as **1/ℓ²** and is unchanged when the ring is doubled from N = 400 to 800 for ℓ ≲ 24–32
  (ℓ/N ≲ 0.06). That is a lattice "pixel" correction. Two caveats: at ℓ = 48–96 the N = 400 values are
  finite-size suppressed (ℓ = 64: 3.1×10⁻⁶ at N = 400 against 5.3×10⁻⁶ at N = 800, review recomputation), and the
  bump-outside point at ℓ = 64 in `entanglement_equilibrium_v1d.png` (~7×10⁻⁴) is a 0/0 round-off artefact: K′_geo
  itself is ≈ 7×10⁻⁶ there and the ratio changes sign between runs. The pre-registered D6 rule ("does not grow when N is
  doubled") was coded with an unregistered tolerance under which it could not fail; applied as written it **fails**
  (|mismatch| grows at ℓ = 32 and 96, by up to ×5.4 at ℓ = 96), which reflects the finite-size suppression at N = 400.
  Every mismatch stays below 5×10⁻⁴, far inside the pre-registered 1 % line (deviation D7 in
  `prereg_entanglement_equilibrium.md`).
- **Long-range couplings** (strength ∝ r^−α) were tried as a way to make the correction fall more slowly. A pre-registered
  confirmation found an excess falling as ℓ^−(α−2) (measured 1.14 / 1.46 / 1.74 against 1.25 / 1.50 / 1.75 for
  α = 3.25 / 3.5 / 3.75), linear in coupling strength. The excess itself is N-converged to ≤ 13 % for ℓ ≤ 64
  (pre-registered C4), but the exponent, fitted over ℓ = 32–128, still drifts upward between N = 1024 and 2048
  (0.95→1.14, 1.34→1.46, 1.64→1.74), so the shortfall from α − 2 may be partly finite-size.
- **The "prism" test** ruled out the simplest explanation: the excess is not a wavelength-dependent light speed inserted into
  the standard formula.
- **Bookkeeping and decomposition** (pre-registered in `prereg_bookkeeping_decomposition.md`). The pre-registered
  verdicts were: bookkeeping "accounting" for all three α; decomposition "non-local" at ℓ = 64 for all α under the
  primary mid-profile ansatz, and "mixed" at every ℓ under the site ansatz (`decomposition_fit.csv`). A *post hoc*
  held-out analysis (not pre-registered) found that the fitted position-dependent reweighting of the standard profile
  predicts a held-out width-2 bump 800–35,000 times better than the standard formula
  (`decomposition_heldout_width2.csv`). The fitted reweighting is concentrated at the region's edges (+11–19 % at the
  outermost site), consistent with known lattice deviations from the Bisognano–Wichmann profile (Eisler & Peschel
  2017; Eisler, Tonni & Peschel 2019; Giudici et al. 2018); none of these papers treats r^−α couplings or reports an
  edge reweighting of this size. The review of 3 Dec 2026 found that this fit cannot tell local from non-local
  kernels: adding a deliberately non-local term (3 % of ‖S′‖) to the data leaves the cross-validated residual and the
  held-out prediction unchanged (one configuration, provisional). The excess is therefore **consistent with, but not
  shown to be, a local edge reweighting** at the level of that fit. The kernel-level test below replaces it.
- **Kernel-level locality test (3 Dec, pre-registered:
  [`prereg_modular_locality.md`](docs/preregistrations/prereg_modular_locality.md)).** Bump-response fits cannot settle
  locality, so the test works on the exact modular Hamiltonian itself, computed at 1200–2400-bit precision (ℓ = 16–128;
  N = 1024 and 2048). It splits the difference between the exact kernel and the Bisognano–Wichmann kernel into two
  parts: the best *local reweighting* of the chain's own energy density, and a remainder. The split is made in the
  relative-entropy (BKM) metric of the state.
  - Validation on planted kernels: 432/432 recoveries of the planted non-local share (max error 9.9×10⁻⁴), 27/27 nulls,
    36/36 of the reviewer's 3 % cases labelled non-local, and 8/8 range classes. The first version of the planted check
    failed because of a construction error; it was logged and re-registered (v2) before any long-range kernel was
    computed. The decision thresholds did not change.
  - Result (λ = 0.5): 95.6–97.7 % of the squared distance to the standard form is a local reweighting. The non-local
    share φ is 0.155–0.166 for α = 3.25 and 0.181–0.189 for α = 3.5, both "local reweighting" (pre-registered threshold
    0.2). For α = 3.75 it is 0.206–0.211, "mixed", by 0.006–0.011. The remainder has a fixed range of ≤ 2 sites and
    does not grow with ℓ.
  - The reweighting has two parts. An edge rise is independent of ℓ: +19 / +14 / +11 % on the outermost site, matching
    the earlier fit to 0.004. A small interior rise falls roughly as ℓ^−(α−2) (post hoc).
  - The ℓ^−(α−2) excess of the confirmation bump is carried by the interior part of the local reweighting for ℓ ≥ 32,
    not by the edge rise. This answers the open wording point.
  - **v3 (4 Dec 2026, pre-registered in `prereg_modular_locality_v3.md`):** λ = 0.25 and 1.0 at α = 3.25–3.75, and
    α = 3.0 and 3.9 at λ = 0.5 (N = 1024, ℓ ≤ 64; 8/8 planted checks passed). φ = 0.13–0.23 everywhere, rising
    smoothly with λ and with α (λ = 0.5, ℓ = 64: 0.129, 0.155, 0.181, 0.206, 0.219 for α = 3.0–3.9); the remainder has a
    fixed range of 2–3 sites in every case. The verdict labels are therefore not λ-robust: "mixed" (φ > 0.2) at λ = 1.0
    for α ≥ 3.5 and at λ = 0.5 for α ≥ 3.75, "local" below. Nothing approaches the non-local line (0.5).
  - Limits: three coupling strengths, α = 3.0–3.9, ℓ ≤ 64 for the pre-registered decisions. The result holds in one metric and
    for one choice of "local". Bump-level tests capture only 5–31 % of a planted non-local term, so bump-level "local"
    statements are lower bounds on non-locality. Two gates failed as worded and are logged: probe placement (passes on
    rerun) and a closure tolerance (1.9×10⁻⁸ against 1×10⁻¹²). Details:
    [`modular_locality_note.md`](02_entanglement_equilibrium/long_range/modular_locality/modular_locality_note.md).

**Conclusion:** a discrete substrate gives a correction falling as (grain size ÷ region size)². With a Planck-scale grain,
that is about 10⁻⁷⁰ for a lab-sized region. Making it fall more slowly requires long-range wiring, which comes with
wavelength-dependent light speed. Gamma-ray-burst timing constrains that strongly only at α = 3 (linear energy
dependence; Abdo et al., Nature 462, 331 (2009)); for 3 < α < 4, where the excess was measured, photon timing alone
does not close it (section 6). The nearest-neighbour deviation was traced to known lattice physics; whether the
long-range excess is local is not settled (see above).

### 3. Is the rendered output classical? (open, decided by experiment)

If spacetime is rendered as classical output, gravity cannot entangle two masses (Bose et al., arXiv:1707.06050; Marletto &
Vedral, arXiv:1707.06036).

- **BMV toy test** at proposal parameters (10⁻¹⁴ kg masses, 250 µm superpositions, 2.5 s): quantum gravity entangles the
  masses (negativity 0.078; witness ≥ 1.12 from 3,000 sampled settings, optimum 1.16); classical models never do. The witness survives environmental dephasing only
  below about 0.03 per second if dephasing acts over the 2.5 s interaction (≈ 0.02 per second if the full ~3.5 s flight
  of Bose et al. dephases).
- **Literature status (October 2026).** Oppenheim's classical-quantum gravity requires a trade-off: classical gravity must
  either make masses jitter (diffusion) or destroy their superpositions (decoherence).
  - The ultra-local continuous version is already ruled out according to Oppenheim et al. (Nature Communications 14,
    7910, 2023), whose wording is that the result "suggests" the δ(x,y) kernel is already ruled out; Janse et al.
    restate it plainly. Continuous noise with a diffusion coefficient independent of the Newtonian potential is
    excluded. With potential dependence, it needs about 20 orders of suppression; discrete theories are not
    ruled out.
  - The ultra-local discrete and non-local continuous versions survive. Using only direct acceleration measurements on
    Earth, the windows are 10⁻¹⁶ ≥ l_P³D₂/m_P ≥ 10⁻²⁵ (9 orders) and 10⁻²⁴ ≥ l_P²D₂ ≥ 10⁻³⁵ (11 orders) (Janse et al.
    Eqs. 4–5, which omit units; the first combination was written l_P³m_P D₂ here before 4 Dec 2026). In SI the second
    is in kg² s m⁻¹: Oppenheim et al. define D₂ in kg² s m⁻³ (under Eq. F6), and Janse et al.'s Eq. 2 is the same SI
    expression. Oppenheim et al.'s F18 text, and this README until 4 Dec 2026, write kg s m⁻¹ (`06_derivation/README.md`,
    stage 2, "Units") (Janse et al.,
    Phys. Rev. Research 6, 033076, 2024). Their atom-interferometer point (Asenbaum et al.) falls below the discrete
    lower bound and is one order above the non-local limit. The authors say they are unsure whether that experiment
    can validly set an upper bound.
  - Oppenheim's October 2026 status update (blog, part II, superposer.substack.com) shows a figure in which "about
    five orders of magnitude remain open". There a positivity-and-covariance condition caps the Newtonian-potential
    fluctuations from above, and a grey region is conjectured to violate general covariance. This is a blog figure,
    not a peer-reviewed bound. It was checked from search excerpts of the caption (the site refuses automated
    retrieval), and the figure itself was not read.
  - Fabiano, Fujita, Matsumura & Carney (arXiv:2603.26075) show any non-quantised gravity must inject a minimum noise.
    An acceleration-noise measurement near 10⁻¹⁸ m/s²/√Hz (the threshold √(G/d³) for masses ~1 mm apart, about 1000×
    below LISA Pathfinder) would exclude Oppenheim's model completely *if* classical-quantum gravity cannot entangle
    masses, an assumption the authors adopt but note is disputed. Without that assumption the excluded region is
    partial and depends on the cutoff ℓ (46 mm in their example).
- **Coloured noise, a possible substrate-specific escape, is dead in the toy model.** Noise quiet at low frequencies
  first appeared to block entanglement, but only in an instantaneous snapshot. A detector that averages over the fast
  jitter sees through it: with the state prepared in the slow (detector-bandwidth) variables, blocking requires the
  noise *at the experiment's own frequency* to reach roughly the ordinary threshold: 0.66–0.93× for cutoffs 30–100,
  0.75–1.4× for cutoff 10 and 1.06–3.3× for cutoff 3, when the entanglement must reach 5–20 % of its noiseless maximum
  (`coloured_noise_slowframe_converged.py`, converged in time step). The 5–20 % detectability criterion was chosen
  *post hoc* (7 Nov), after the first criterion failed to converge. The preparation choice is a judgement call: with
  the October initial condition (p in vacuum, filter stationary), blocking at cutoff 10 needs only 0.16× at the
  oscillator frequency. Colouring the noise buys nothing under the slow-frame preparation. (The earlier 4.0× (cutoff
  30) and 1.8× (cutoff 100, from a run not in the archive) counted any entanglement above 10⁻⁹. That criterion does
  not converge: the threshold grows as 1/dt.)

**Conclusion:** the classical-render branch is the one version of the idea that can still fail cleanly. Planned experiments
(millikelvin torsion pendulums; Angeli et al., arXiv:2501.13030) and improving noise measurements will decide it.
**What would settle it** (watch list: [`docs/watch_list/watch_list.md`](docs/watch_list/watch_list.md)).
1. **An absolute measurement of excess acceleration noise between two gravitating masses** at √S_a ≈ √(4Għ/d³) per
   mass. That is 5×10⁻¹⁸ m s⁻²/√Hz at d = 1 mm, or ~1×10⁻²⁰ m s⁻²/√Hz for the 6 cm, 2.55 kg osmium spheres of the
   Angeli et al. millikelvin torsion-pendulum proposal (which needs Q/T ≈ 2×10¹⁴ K⁻¹, or 2×10¹² K⁻¹ with 1 %
   thermal-noise subtraction). Seeing no excess at that level means gravity is entangling. That excludes every
   non-entangling classical model, and Oppenheim-type gravity too if it cannot entangle, a premise disputed by Aziz &
   Howl (Nature 646, 813, 2025). No experiment with a published date is due to reach this level.
2. **For the two surviving Oppenheim models**, an acceleration-noise figure of merit S_a·N below ~10⁻¹⁰–4×10⁻⁸ m² s⁻³
   (ultra-local discrete) or ~10⁻¹⁷–3×10⁻¹² m² s⁻³ (non-local continuous). The range comes from the choice of lower
   bound: Janse et al.'s 10⁻³⁵ is not derived in their paper and could not be reproduced, neither from Oppenheim et
   al.'s inputs (10⁻⁴⁰) nor from the decoherence input Janse et al. cite (Fein et al. 2019, 25 kDa at 133 Hz:
   1.3×10⁻³⁸). Converting between D₂ and S_a·N also needs a nuclear radius: Oppenheim et al.'s 1 fm and physical
   radii (~3 fm) differ by ×36 in the non-local model (`03_classical_gravity/janse_window_check.py`). The window
   can also be closed from the decoherence side, by a ~10⁹–10¹⁰ u superposition coherent for ~100 s (MAQRO-class,
   undated). MAGIS-100 (installation ends late 2027, commissioning from 2028) would reach far below both windows. It
   counts only if a relative atom-interferometer measurement is accepted as a bound on spacetime diffusion, which
   Janse et al. question.

### 4. Noise that tracks information, not mass (narrowed to one open version)

The one candidate signature that differs from Oppenheim-type gravity: if rendering costs depend on information content,
objects of equal mass but different internal structure should decohere differently. Three information measures were
tried: internal entropy (D1), atom count at fixed mass (D2) and configurational bits (D3). Model: extra decoherence
Γ = Λ × I, white and non-dissipative. Full details: [`05_information_noise/RESULTS.md`](05_information_noise/RESULTS.md).

- **Interferometric ceilings** (C70; the 28.2 kDa, 1,948-atom oligoporphyrin C₇₀₇H₂₆₀F₉₀₈N₁₆S₅₃Zn₄; ~170 kDa sodium
  clusters): Λ ≲ 1.2×10⁻³ s⁻¹ per k_B of entropy, ≲ 2.7×10⁻³ s⁻¹ per atom, ≲ 0.03 s⁻¹ per configurational bit (order
  of magnitude). Experimental inputs were checked against the papers; several others are assumptions flagged ASSUMED
  in `information_noise_bounds.py` (C70 δ = 0.2; porphyrin T = 500 K and d = 266 nm; Na internal T = 80 K), and the
  per-bit ceiling rests entirely on an assumed 590 configurational bits.
- **Local reading excluded for all three measures.** If the noise acts on each constituent, it heats ordinary matter.
  Earth's heat flow, cryogenic bulk-heating limits and Antarctic ice rule it out by factors of 240–76,000 below
  today's interferometric ceilings, for any localisation length from 1 nm to 1 mm (pre-registered).
- **Whole-body reading survives.** If only the centre of mass of an isolated body is localised, at a rate set by its
  total information, matter-wave interferometers are the most sensitive probe for r_c ≳ 10 nm: 45–75× (entropy) and
  110–200× (atoms; post hoc, not pre-registered) better than LISA Pathfinder for r_c = 100 nm–1 mm. Below
  r_c ≈ 6–9 nm LISA Pathfinder is the stronger probe (at r_c = 1 nm by 79× for entropy and 32× for atoms). This
  reading also needs a rule for what counts as a "body", and without one it is not yet a well-defined model.
- **Forecasts corrected.** A heating series must fit against thermal-emission decoherence (time-dilation decoherence
  is zero for horizontal separations). The gold-vs-oligoporphyrin comparison at 25 kDa, with the atom density of the
  demonstrated fluorinated porphyrin (1,948 atoms per 28.2 kDa) and realistic systematics, reaches only 4.4–16× *above*
  today's ceiling (12 ms flight, 5–20 % species systematics; `forecast_output.txt`, rerun 3 Dec 2026 with the corrected
  atom density), and it targeted a local D2 coupling that heating already excludes.
- **Composition test and heating cutoff (6 November, corrected 7 Nov; code in
  [`05_information_noise/`](05_information_noise)).** Rates that depend on the
  quantum state (von Neumann entropy, mutual information) make the dynamics nonlinear and risk faster-than-light
  signalling. Measures that are fixed operators stay linear: atom count, and also thermodynamic entropy or
  configurational degeneracy written as functions of the internal Hamiltonian. A "body" must be defined by binding
  forces, not by the state. The per-atom version can evade heat budgets if its noise is cut off at high frequency;
  how high depends on the noise's spatial correlation, which the model does not yet specify. This frequency-cutoff
  escape, and the correlated-field (CSL-like) case, are due to Adler & Vinante (PRA 97, 052119, 2018); what is added
  here is the independent-per-atom case. If the noise is independent between atoms (as the linear-in-N rate requires),
  the cutoff must sit below ~120–220 GHz if sharp or ~17–26 GHz if gradual *at r_c = 100 nm* (`heating_cutoff.py`).
  These limits depend on r_c through the heat suppression required: over the pre-registered range r_c = 1 nm–1 mm the
  binding limit (minimum over the Earth and cryogenic benchmarks; the cryostat is the stricter one for independent
  noise) runs from ~8 GHz (sharp) / ~0.3 GHz (gradual) at r_c = 1 nm to ~147 GHz / ~22 GHz for r_c ≥ 1 µm
  (`heating_cutoff_rc_scan.py`, table in `05_information_noise/RESULTS.md`). If it is a field correlated over r_c, the
  limits at r_c = 100 nm are ~1.1–1.9 GHz (sharp) or ~33–130 MHz (gradual), but the interferometric ceilings would then
  need N² scaling. An isolated levitated nanoparticle is ~2–3×10⁴ weaker per atom than the sodium-cluster
  interferometer at r_c = 100 nm (~600–900× at 10 nm), so
  matter-wave interference remains the decisive probe. Helium cryostats probe lower frequencies, but no measured
  residual heat leak suitable for a bound was found.

**What would settle it** (watch list: [`docs/watch_list/watch_list.md`](docs/watch_list/watch_list.md)).
No experiment can settle this branch until the model predicts a rate Λ; today's ceilings can only be lowered.
Inside classical-quantum gravity ([`06_derivation/`](06_derivation), stages 1 and 2) the rate is either predicted
or bounded, and is always far below reach:
- With one field (Route A), the rate is predicted, at ≤ 10⁻¹³ of today's ceilings.
- With a separate field (Route B), the trade-off guarantees at most 10⁻⁴⁰ of the ceilings (10⁻³⁵ in the discrete
  CQ model).
- Planck naturalness would fix the separate-field rate at ≤ 10⁻²⁴ in the continuous model, where the same convention
  is marginal for gravity's own field. In the discrete model it fails for gravity by 26 orders and would decohere
  every interferometer object 10¹⁷–10²³ times faster than observed.
- **The scaling does not match the model of this section.** In the separate-field route the rate grows as I²/R
  (coherent sourcing through the field, Diósi–Penrose form), not linearly as Γ = Λ·I. The ceilings and forecasts above
  assume the linear form, so they do not apply to that route as stated. Restated for the I²/R form
  (`05_information_noise/dp_form_ceilings.py`), interferometers bound its strength 8×10²³ times more weakly than the
  equivalence principle does.
- Only matter-wave interferometry with heavier, slower particles lowers them materially. Sodium clusters of ≥ 1 MDa
  at ~25 m/s with ≤ 5 % unexplained visibility loss would reach ~1.5×10⁻⁵ s⁻¹ per atom, about 180× lower (an undated
  outlook in Pedalino et al.).
- A space interferometer with 10⁹–10¹⁰ u particles held for 100 s would reach ~10⁻¹¹–10⁻¹² s⁻¹, within 4–40× of a
  gravity-strength reference rate of 2.6×10⁻¹³ s⁻¹ (undated proposal).
- Force-noise sensors do not compete: LISA Pathfinder is ~110× weaker at r_c = 100 nm, and LISA's requirement is no
  better. A millikelvin torsion pendulum would bound the per-atom rate far more tightly only if a fibre-suspended bob
  counts as an isolated "body".
- For the per-atom version with a frequency cutoff, calorimetry would need ~10⁻¹⁴–10⁻¹⁸ W/kg to close a 1 GHz
  cutoff, so it cannot close that escape.

What would settle the branch is a derived Λ, followed by an interferometer that reaches it. Within classical-quantum
gravity no route gives an observable rate; a testable version would need physics outside that framework (an
un-derived collapse-type kernel), or a short-range information field. The latter would need a range of a few µm or
less (force tests exclude gravitational-strength Yukawa forces above 38.6 µm) and a Yukawa strength of order 10³–10⁸
times gravity's, where the trade-off would then guarantee visible decoherence (`06_derivation/short_range_field.py`;
whether Casimir-regime experiments allow that has to be read from their exclusion curves).

### 5. The earlier HFS program: probe and size checks (closed)

The Hologram-First Substrate (HFS) program had already retired its ontological framing and kept one prediction: operators
grow faster on ladder-shaped interaction graphs than on chains. The October checks reused the original estimator unchanged
and reproduced the record exactly before changing anything.

- **Survives:** the chain–ladder separation is ≥ 0.25 for every probe position. For the end-site probe Z₀ it is
  converged in system size (chain α = 0.402 ± 0.004 at N = 10, 0.387 ± 0.009 at N = 12, 0.394 ± 0.005 at N = 40; the
  size check used Z₀ only).
- **Retired:** the ratio band 1.8–2.1 (holds within ~2 sites of the chain ends, 6 of 10 probe sites, and fails for
  central and site-averaged probes); the "dip" from adding one diagonal (a probe-site effect on the early Lanczos
  coefficients that reverses on the site average); and the claim that the experiment becomes classically impossible
  beyond ~40 qubits (exact b₁…b₂₄ for a 40-site chain take ~13 s per seed on a laptop, `hfs_pauli_exact.py chain40`;
  this is shown for quasi-1D motifs and n ≤ 20–24).
- **Incidental:** the energy-basis Lanczos estimator loses precision past n ≈ 17. The record's numbers (N ≤ 10) are
  unaffected. The N = 12 size-check row was affected: its chain value is corrected from 0.390 to 0.3865 ± 0.0089 with
  exact Pauli-string Lanczos (3 Dec 2026); the conclusion is unchanged (N = 10 vs 12 differ by 1.5 combined SE, below
  the pre-registered 3 SE). The ladder N = 12 row, rechecked the same way on 4 Dec 2026, was unaffected
  (0.7365 ± 0.0093, identical per seed to 2×10⁻⁷). `figures/hfs_checks.png` is redrawn from the committed tables
  (`04_hfs_checks/make_hfs_figure.py`).

### 6. Does the substrate have a preferred frame? (closed by naturalness; data close α = 3 and the lattice, not 3 < α < 4)

A substrate with a fixed grain picks out a rest frame and changes how fast high-energy particles travel. Both models
here slow particles down (lattice dispersion; long-range wiring per the prism test), so the relevant bounds are
time-of-flight and cosmic-ray ones, not decay thresholds. Details: [`07_lorentz_bounds/`](07_lorentz_bounds).

- **Nearest-neighbour lattice (quadratic effect):** GRB 221009A photons alone allow a grain up to ~10⁻²⁷ m.
  A lattice gives every quark, gluon and lepton the same coefficient, η = −g²/12 for a grain a = g l_P, but a hadron
  inherits only the share carried by its fastest partons (Gagnon & Moore 2004): η_p = 0.0055 η and η_π = 0.0114 η.
  The pion is therefore slowed 2.1 times more than the proton (2.05–2.11 for any split between quarks and gluons), and
  protons emit pions in vacuum above p_VC ≈ 10^19.67 (a/l_P)^−1/2 eV. The earlier cosmic-ray scan left this out
  (revised 4 Dec 2026: `07_lorentz_bounds/parton_vc_check.py`, `figures/uhecr_lattice_pion_vc.png`).
  - **Revised 6 Dec 2026: mixed-composition fit** (`07_lorentz_bounds/crpropa/mixed_fit_report.md`,
    `figures/uhecr_lattice_mixed_fit.png`). The Auger spectrum above 10^18.7 eV and ⟨Xmax⟩, σ(Xmax) were fitted with a
    single source population of p/He/N/Si/Fe at free fractions (Auger-style rigidity cutoff), with and without the lattice
    term, profiling over spectral index, cutoff and energy scale. No lattice term improves the fit. With EPOS-LHC (the only
    hadronic model that fits acceptably, p = 0.02) the profile likelihood excludes **a ≳ 10^−0.4 l_P** (Δ = 3.84 at
    log10(a/l_P) = −0.44; −0.82 to −0.37 across variants with acceptable fits). Sibyll 2.1 and QGSJetII-04 give −0.9, but
    they fit poorly. This assumes no particular composition and is 1.9 dex stronger than the composition-free floor. The
    pure-proton numbers below need a composition the Xmax data do not favour.
  - **Added 7 Dec 2026: pseudo-data calibration of that bound** (`07_lorentz_bounds/crpropa/results_toys/`,
    `figures/uhecr_lattice_toys_calibration.png`, CHANGES P5-28). Without a lattice, the expected crossing has median
    10^−0.54 l_P (68 % range −0.66 .. −0.46); the observed −0.44 is at the 87th percentile. The Δ = 3.84 threshold gives
    false exclusions in 4.5–7.5 % of pseudo-datasets near the bound; calibrated thresholds move the crossing only to
    −0.46 .. −0.43. The secondary dip in the profile at +0.3 also appears in pseudo-data without a lattice. A draft paper
    is in `paper/` (P5-29).
  - **Revised 13 Dec 2026: lattice orientation, preferred frame, final-state and photon checks** (`07_lorentz_bounds/crpropa/review3_response.md`). The cubic-lattice dispersion depends on direction; in the straight-line limit, which holds for any magnetic deflection, the EPOS-LHC bound is log10(a/l_P) < -0.26 (-0.37 for fully scrambled directions). The photon-limit term moves the bound by 0.08-0.16 dex; the hadronic final state does not move it.
  - **Revised 12 Dec 2026: emission cascade with inelastic emission** (`07_lorentz_bounds/crpropa/lattice_uhecr_inelastic_results.md`,
    CHANGES P5-31 .. P5-33). Emission above threshold now follows the computed emission spectra: elastic N → Nγ with the
    nucleon's Sachs form factors, inelastic N → Xγ from measured structure functions (Christy–Bosted, ALLM97), and pion
    emission. This replaces the fixed emission fraction. The EPOS-LHC bound becomes **a ≲ 10^−0.37 l_P** (−0.40 .. −0.34
    with thresholds calibrated on 800 pseudo-datasets per hypothesis and two alternative truths); −0.65 .. −0.03 across
    variants with acceptable fits; −0.28 with the X_max scale profiled as a nuisance. Pure protons: −2.1 (−3.6 .. −1.9).
    The numbers in the two bullets above are superseded.
  - **Revised 5 Dec 2026 (evening): headline is now the threshold floor** (`07_lorentz_bounds/crpropa/
    crpropa_followup_report.md` §4, `figures/uhecr_lattice_crpropa_viable.png`). Nucleons observed at E/A must lie below
    the N → Nγ threshold: log10(a/l_P) < 2[19.038 − log10 E + log10 A]. With Auger's 6 events at 10^20.1–10^20.2 eV, at
    the −14 % energy scale: **a ≲ 10^1.5 l_P for any composition up to iron, and a ≲ 10^−2.0 l_P if those events include
    protons.** This needs only the per-nucleon picture, nothing heavier than iron, and a sharp threshold (supported by an
    order-of-magnitude rate estimate, not a computed rate). It is independent of sources, propagation and the
    pair-production prescription. A spectrum check, fixed in advance (Poisson deviance above 10^19.5 eV, p ≥ 0.003),
    shows that the main source model of the items below does not reproduce Auger's suppression for pure protons, helium
    or iron. Over viable single-species models only: pure protons 10^−2.2 for the best fit (10^−3.7–10^−2.0 over 15
    viable models); pure iron 10^+1.4 (1 viable model, the same as the floor); He 10^−2.2, N 10^−3.2 (best fits). The
    10^−3.4 and 10^−4.0 proton values below come from models that do not fit the measured spectrum.
  - **Revised again 5 Dec 2026: exact pair-production threshold and source-cutoff scan** (`07_lorentz_bounds/crpropa/
    crpropa_followup_report.md`, `figures/uhecr_lattice_crpropa_followup.png`). The item below puts the lattice shift of
    the γγ → e⁺e⁻ threshold at an even e⁺e⁻ split. With subluminal electrons the true threshold is at an uneven split, and
    above ~10^17.4 (a/l_P)^−1/2 eV the shift is 0.090 × as large, so photons are absorbed more. With the exact threshold:
    pure protons a ≲ 10^−3.4 l_P (10^−4.0–10^−2.6); 10 % protons ≲ 10^−2.5 (10^−3.0–10^−2.1); pure iron ≲ 10^−2.6
    (10^−3.4–10^−1.9); 10 % iron ≲ 10^−1.8 (10^−2.6–10^1.9). These replace the numbers below. The bound follows the
    sources' maximum energy: for protons with an exponential rigidity cutoff at 10^20 V it is 10^−2.2, and at low cutoffs
    it falls back to the threshold argument (observed protons at 10^19.65 eV must be below threshold: 10^−1.2 l_P). It also
    needs S_γ > S_e (here 0.769 vs 0.716). If lattice fermions had a p³ coefficient more than 1.09 times the bosons', photon
    decay γ → e⁺e⁻ would open and this photon bound would not apply. With Lorentz-invariant photon absorption, the
    pure-proton bound is 10^−2.5 (spectrum shape only).
  - **Revised 5 Dec 2026, full propagation with all emission channels** (`07_lorentz_bounds/crpropa/`,
    `figures/uhecr_lattice_crpropa_bounds.png`). The same Table II gives photons and electrons ~140 times the proton's
    coefficient (76.9 % and 71.6 % vs 0.546 %), so protons outrun photons and N → Nγ (10^19.04 (a/l_P)^−1/2 eV) and
    N → Ne⁺e⁻ (10^19.05) open 0.64 dex below pion emission; electrons emit e → eγ above 10^18.04. The items below
    include only the pion. CRPropa 3.3.1 1D propagation (p to Fe, 3.0 M primaries) with all four channels, compared
    with the Auger spectrum and SD photon limits, gives (main source model; range over six source models and ±14 %
    energy scale): pure protons a ≲ 10^−4.0 l_P (10^−4.5–10^−3.1); 10 % protons ≲ 10^−3.2 (10^−3.6–10^−2.6); pure
    iron ≲ 10^−3.2 (10^−3.9–10^−2.4); 10 % iron ≲ 10^−2.4 (10^−3.2–10^1.9). The photon limit sets every bound: the
    energy the nucleons shed at the source reaches Earth as photons. Assumptions: sources inject nucleons above the
    emission threshold (softer spectra and lower cutoffs give the weak ends), and pair production uses Breit–Wheeler at
    s − Δ (checked against CRPropa only without the lattice term). Where they overlap, these supersede the pion-only
    items below.
  Pion emission only (semi-analytic, 4 Dec 2026):
  - pure protons: a ≲ 10^−2.1 l_P (was 10^−2.2); larger grains stay excluded, by the proton excess and, above
    ~0.3 l_P, because the ceiling falls below energies where Auger records events;
  - 10 % protons at 46 EeV: protons alone exclude only 10^−1.8 ≲ a/l_P ≲ 10^−0.85 (0.016–0.14 l_P), because pion
    emission removes the protons before they can show an excess. The neutral pions from those protons still decay to
    photons, and above ~0.3 l_P the photons cross the universe unattenuated (they are slowed more than electrons, which
    lifts the pair-production threshold above the background light). Their predicted fraction exceeds Auger's photon
    limits (1.6 / 1.2 / 3.2 % above 10 / 20 / 40 EeV) by a factor 1.1–4 (2–14 with the protons anchored at 10 EeV)
    everywhere from 0.14 l_P to 10^2.7 l_P (`07_lorentz_bounds/vc_photons_nuclei.py`; order of magnitude, so the
    factor-of-a-few margin is not robust). Taken at face value the 10 %-proton bound is back to a ≲ 10^−1.8 l_P;
  - 1 % protons: protons give no bound, and the photons stay below Auger's limits (≤ 0.4 of them, 46-EeV anchor);
  - any composition: nuclei emit pions too, above A·p_VC (superposition, binding ignored). Auger's events at
    10^20.1–20.2 eV need a nucleus whose threshold lies above that, so a ≲ 10^2.6 l_P if they are iron or lighter
    (10^2.0 for silicon, 10^1.4 for nitrogen). This needs no proton component.
  Species-universal coefficients, unphysical for hadrons, would give 10^−3.4–10^−3.0 l_P (|η| ≲ 10⁻⁸–10⁻⁷); Maccione
  et al. 2009's generic |η_p| ≲ 10⁻⁶ is 0.003 l_P read that way, or ~0.05 l_P with parton suppression. Not yet
  included: photons from charged pions and from nuclei, a finite emission rate just above threshold, Fermi motion
  inside nuclei, and moments at scales other than 10¹¹ GeV. Separately, Auger finds that photon-sector bounds depend strongly on the mass composition: without
  protons above 10¹⁹ eV it obtains no electromagnetic bound, and its bounds assume a subdominant proton component up
  to 10²⁰ eV (Auger, JCAP 01 (2022) 023). **Withdrawn (4 Dec 2026):** the earlier "≲ 0.1 l_P even when every particle
  is slowed equally" came from Maccione et al.'s nearly-equal negative-coefficient corner (|η| ~ 10⁻³). Their pion
  vacuum-Cherenkov threshold (Eq. 18) carries an extra factor (2y+1) that exact kinematics rule out. For exactly
  equal hadron coefficients correct kinematics allow no pion emission, and photopion losses vanish (loss length
  > 35 Hubble distances above 10^19.75 eV for |η| ≥ 10⁻⁵). A lattice does not give equal hadron coefficients,
  though (η_π ≈ 2.1 η_p, above), so pion emission is real for it and is now included. The 0.1 l_P figure itself does
  not return: with 10 % protons the grains above ~0.14 l_P are unconstrained by protons, not bounded at 0.1 l_P
  (`07_lorentz_bounds/maccione_check.py`, `parton_vc_check.py`). Caveat: Maccione et al.'s code is not available.
- **Long-range wiring (J_r ∝ r^−α):** the speed shift scales as E^(α−2), so the effect is linear only at α = 3.
  - At α = 3, GRB photon timing gives ≲ 0.17–0.30 Planck lengths, with the coefficient computed from the model
    (κ = 0.34–0.59). This uses the LHAASO abstract value E_QG,1 > 10 E_Pl; the paper body also quotes
    E_QG,1 > 9.3×10¹⁹ GeV (subluminal), which would give 0.22–0.39 Planck lengths.
  - For 3 < α < 4, photon timing alone allows ~10²–10⁶ Planck lengths (indicative).
  - **Cosmic rays for 3 ≤ α < 4** ([`uhecr_longrange_note.md`](07_lorentz_bounds/uhecr_longrange_note.md), semi-analytic,
    order of magnitude). A slower substrate raises the photopion threshold and switches GZK losses off above some
    energy. Unattenuated protons would then appear above 10^20.2 eV, where Auger records no events.
    - With ≥ 10 % protons at 46 EeV, from sources that reach ≥ 10^20.5 eV, the grain is ≲ 10⁻¹⁴ l_P at α = 3. At
      α = 3.95 it is ≲ 10⁻⁴ l_P (universal coefficients) or ≲ 10⁻³ l_P (parton-suppressed hadron coefficients).
      The weakest band edge is 10^−2.3 l_P. Caveat (4 Dec 2026): the parton-suppressed values leave out pion emission
      in vacuum, which the lattice check shows can turn the bound into a band for mixed compositions; not yet rerun
      for the long-range model.
    - Pure protons give bounds ~0.4 dex stronger. With 1 % protons the bounds are ~0.6 dex weaker, and for α ≤ 3.3
      some source models give no bound.
    - **With no protons above ~10^19.5 eV, cosmic rays give no bound**, and the window stays at the photon-timing level.
      Auger's 2025 composition results disfavour a significant light fraction above 50 EeV. Heavy nuclei add nothing:
      in the superposition picture the photodisintegration threshold shift cancels at first order.
    - No published UHECR bound for subluminal non-integer n was found; generic-n threshold kinematics exist
      (Martínez-Huerta & Pérez-Lorenzana 2017) and are applied here. The calculation uses continuous losses on the CMB
      only. A measured proton fraction above 10^19.6 eV (AugerPrime) would decide which case applies.
- **Naturalness overrides both:** a Planck-scale preferred frame generically leaks percent-level Lorentz violation into
  low-energy physics unless fine-tuned (Collins et al., PRL 93, 191301 (2004)). The class survives only with a
  protection mechanism.
- **Correction (4 Dec):** the first version's long-range formula had the coefficient inverted and assumed a linear
  effect for all α.
- **Correction on the record:** the first pass used faster-than-light bounds, which do not apply to a slowing substrate.
- **What remains:** Lorentz-invariant discreteness (causal sets). Literature check
  ([`docs/reports/causal_set_literature_check.md`](docs/reports/causal_set_literature_check.md)): "swerves"
  (momentum diffusion) are excluded at any natural strength by the cold relic-neutrino background, k < 10⁻⁶¹ GeV³;
  "everpresent Λ" was the one live prediction. Tested 4 Dec (pre-registered, [`08_everpresent_lambda/`](08_everpresent_lambda)):
  Model 1 is strongly disfavoured by DESI DR2 BAO alone (Δ₁ ≈ 27, Monte Carlo-limited; bootstrap 26–29). With a
  constant mean added, DESI shows no preference for fluctuations and bounds α < 1.7×10⁻³ at the pre-registered
  threshold λ = 3.84. That threshold is the two-sided χ²₁ value; for a one-sided limit with the null on the boundary it
  corresponds to about 97.5 %, and the one-sided 95 % threshold 2.71 gives α < 1.3×10⁻³
  (`08_everpresent_lambda/h2_threshold_check.py`). Neither asymptotic threshold holds for this likelihood: a
  pre-registered mock calibration (1,000 mock DESI data sets per α) gives **α < 2.9×10⁻³ (95 %)**, looser than both
  (at α = 0.002 the asymptotic thresholds would wrongly exclude 15–20 % of true universes). The supernova-preferred value
  (≥ 5.1×10⁻³) is excluded either way.

---

## Status at a glance

| Thread | Status | Ended in |
|---|---|---|
| One-way vs write-back rendering | Closed | Indistinguishable from a random-pairing control (v7, N ≤ 20) and from shuffled-bond feedback (v8, N ≤ 18); the v7b N = 18 gap did not replicate (pre-registered). Code and outputs in `01_rendering_toy_models/v7_v8/` |
| Entanglement-equilibrium correction | Closed | Lattice correction ∝ 1/ℓ². Long-range excess: the exact modular Hamiltonian is 96–98 % (squared BKM distance) a local reweighting of the energy density, with an ℓ-independent edge rise of +11–19 % and an interior part that carries the ℓ^−(α−2) excess. The remainder has a fixed range of ≤ 2 sites (φ = 0.15–0.21; "mixed" at α = 3.75 by ≤ 0.011). Tested for λ = 0.5, ℓ ≤ 64 (128 secondary); v3 extends to λ = 0.25–1.0 and α = 3.0–3.9: φ = 0.13–0.23, rising smoothly with λ and α, range fixed at 2–3 sites. The earlier response-level verdicts ("accounting"; "non-local" at ℓ = 64; "mixed") came from a test without power |
| Rendering cost (Diósi–Penrose) | Not simulated | Simplest (parameter-free) version ruled out by the Gran Sasso underground test (Donadi et al., Nat. Phys. 17, 74 (2021)) |
| Finite substrate capacity | Not simulated | Constrained by the Fermilab Holometer (null; Chou et al., PRL 117, 111102 (2016)) |
| Classical rendered output | **Open** | Narrow window. Settled by an absolute excess-noise measurement between two gravitating masses at √(4Għ/d³) (5×10⁻¹⁸ m s⁻²/√Hz at 1 mm; mK torsion-pendulum proposal, undated), or for the Oppenheim models by S_a·N ≲ 10⁻¹⁰–4×10⁻⁸ (discrete) / 10⁻¹⁷–3×10⁻¹² (non-local) m² s⁻³. MAGIS-100 (2027–28) reaches this only if atom-interferometer bounds are accepted ([watch list](docs/watch_list/watch_list.md)) |
| Coloured-noise escape | Closed (toy model) | Escape fails once detector bandwidth is respected: blocking entanglement needs noise at the experiment's own frequency near the white-noise threshold (0.66–3.3×) |
| HFS operator growth | Closed | Ordinary spin-model result; usable only as a hardware benchmark |
| Information-dependent noise | **Open (narrow)** | White per-atom noise excluded by heat budgets; survives as centre-of-mass noise per bound atom, or with a high-frequency cutoff (MHz–GHz for correlated noise; ~17–220 GHz for independent per-atom noise at r_c = 100 nm, ~0.3–260 GHz over r_c = 1 nm–1 mm). Needs a predicted rate; inside classical-quantum gravity both routes of `06_derivation/` (row below) give unobservable rates, and the separate-field route scales as I²/R, not linearly. Without a predicted rate no experiment settles it; the next ceiling drop (38–180×) needs ≥ 1 MDa cluster interferometry (undated) ([watch list](docs/watch_list/watch_list.md)) |
| Preferred-frame substrate grain (3 Dec, revised 4–5 Dec) | Closed, conditionally | Generic Planck-scale preferred frames are excluded by naturalness (percent-level low-energy Lorentz violation). With a protection mechanism: lattice, mixed-composition fit to the Auger spectrum and Xmax (6 Dec; §6): a ≲ 10^−0.4 l_P with EPOS-LHC (−0.8 to −0.4 across acceptable variants), no single composition assumed; threshold floor from Auger's highest-energy events (5 Dec, evening): a ≲ 10^1.5 l_P for any composition up to iron, ≲ 10^−2.0 l_P if those events include protons; full propagation with spectrum-viable sources adds little for pure protons (best fit 10^−2.2) and nothing for pure iron. Earlier the same day, with source models later found not to fit the spectrum: ≲ 10^−3.4 l_P (pure protons) to ≲ 10^−1.8 l_P (10 % iron), set by Auger's photon limits; assumes sources inject nucleons above threshold (for proton sources cut off at 10^20 V: ≲ 10^−2.2) and S_γ > S_e (§6). Earlier 5 Dec values with the symmetric-split threshold: ≲ 10^−4.0 to ≲ 10^−2.4 l_P. Pion emission only (4 Dec, semi-analytic): lattice ≲ 10^−2.1 l_P (pure protons) or ≲ 10^−1.8 l_P (10 % protons: protons exclude 0.016–0.14 l_P, and photons from pion emission in vacuum exceed Auger's photon limits by a factor 1–14 up to 10^2.7 l_P; order of magnitude); for any composition ≲ 10^2.6 l_P from pion emission by nuclei, if Auger's top events are iron or lighter (§6; Maccione et al.'s 0.1 l_P corner withdrawn); long-range α = 3 ≲ 0.3 l_P (0.4 with LHAASO's 9.3×10¹⁹ GeV); 3 ≤ α < 4: ≲ 10⁻¹⁴ (α = 3) to ≲ 10⁻⁴–10⁻³ l_P (α → 4) **only if** ≥ 10 % protons at 46 EeV reach ≥ 10^20.5 eV; otherwise open to photon timing (~10²–10⁶ l_P) ([`07_lorentz_bounds/`](07_lorentz_bounds)) |
| Causal-set swerves (literature) | Closed | Cold relic neutrinos bound the diffusion constant k < 10⁻⁶¹ GeV³ |
| Everpresent Λ, Model 1 (causal sets; 4 Dec) | Strongly disfavoured | DESI DR2 BAO alone: Δ₁ ≈ 26–29 relative to ΛCDM (Monte Carlo-limited, ESS 2.2; 30.8 and 27.3 with 10× more seeds at α = 0.005 and 0.007; pre-registered threshold 9) ([`08_everpresent_lambda/`](08_everpresent_lambda)) |
| Everpresent Λ with constant mean (Tsilioukas variant) | Bounded | No preference for fluctuations; mock-calibrated α < 2.9×10⁻³ (95 %; the asymptotic 1.7×10⁻³ and 1.3×10⁻³ were too tight), excluding the supernova-preferred amplitude |
| Information coupling in classical-quantum gravity (stage 1, 7 Nov; stage 2, 4 Dec) | Unobservable in both routes | One field (Route A): MICROSCOPE bounds ε ≤ 4×10⁻¹³, information-dependent decoherence ≤ 10⁻¹³ of today's ceilings. Separate field (Route B): the trade-off fixes only the product of noise and decoherence, and guarantees at most 10⁻⁴⁰ of the ceilings (ε ≤ 3×10⁻⁶, MICROSCOPE; Eöt-Wash and LLR are weaker). Planck naturalness would fix the rate (Diósi–Penrose form, ∝ I²/R) at ≤ 10⁻²⁴, but the same convention is marginal for gravity's own field (excluded or allowed depending on the nuclear radius in Janse et al.'s bound). Discrete CQ model: guaranteed ≤ 10⁻³⁵; Planck naturalness excluded outright. A short-range information field (range ≲ few µm) is the remaining opening. Pre-registered, continuous model with a post-run amendment ([`06_derivation/`](06_derivation)) |

---

## Corrections and lessons

Errors made during the project, kept on the record:

1. **v5 locality artefact** (code error): compared states at mismatched times. Caught by a no-kick control
   in a later run. The same bug is in v3, v4, `run_14.py` and `run_18.py` (found in the review of 3 Dec 2026), so their
   locality correlations and scatter panels (including the 14/18-qubit "locality holds at every size" result
   reported on 16 Oct) are uninterpretable as well. Only v1/v2 (no propagation) and v6 (time-matched reference, never run)
   are free of it. Header notes were added to the affected scripts; their code is unchanged.
2. **Invalid entanglement witness** in the first BMV script: flagged a product state as entangled. Caught by the script's
   own self-test and replaced.
3. **Finite-size worry about HFS** (review error): claimed N = 10 was too small. Wrong; the operator spreads about
   one site per two to three Lanczos steps.
4. **Coloured-noise "survival"**: the first analysis measured an instantaneous snapshot and used a biased initial
   condition. A cross-instrument "prediction" built on it was retracted.
5. **Information-noise forecast**: compared against time-dilation decoherence, which is zero for
   horizontal separations, instead of thermal emission; proposed a headline test of a per-atom coupling that bulk
   heating already excludes; assumed an undemonstrated beam species and optimistic systematics. Corrected in
   `05_information_noise/` (review in `information_noise_review.md`).
6. **Heating-series forecast**: the first version of the curve-shape test used a badly scaled decision rule and
   reported 0 % discrimination everywhere; corrected to a proper Δχ² > 9 comparison before results were reported.
7. **Several pre-registered rules failed as worded** (open-chain metric bump, quench ratio, |residual| slope readout).
   Each failure and its diagnosis is logged in `docs/preregistrations/`.
8. **Slow-frame coloured-noise numbers** (4.0× and 1.8×): the criterion "any entanglement above 10⁻⁹" is not converged
   in time step; it grows as 1/dt, because smooth noise always loses to the coupling at short enough times. Replaced
   (7 Nov) by a detectable-entanglement criterion, which converges. The qualitative conclusion is unchanged.
9. **Per-atom heating cutoff** (6 Nov notes): computed from the wrong excess factors and a noise model inconsistent with
   the bounded rate. Corrected in the notes' §10 and in `05_information_noise/heating_cutoff.py`. The corrected values
   were then quoted as independent of r_c; they are the r_c = 100 nm values (r_c dependence now tabulated by
   `heating_cutoff_rc_scan.py`).
10. **Inverted long-range coefficient** (section 6, `07_lorentz_bounds/`): the first version of the long-range grain
    formula had κ inverted (a_max = κħc/Λ₁ instead of ħc/(κΛ₁)), set κ = 1, and assumed a linear (n = 1) effect for
    all α. Corrected: κ is computed, n = α − 2 (see `07_lorentz_bounds/README.md`, Correction history).
11. **Faster-than-light bounds applied to a slowing substrate** (section 6, first pass): photon-decay and splitting
    bounds were used, although both substrate models slow particles down. With the correct sign, photons alone allowed
    ~10⁻²⁷ m for the lattice, and the cosmic-ray proton bound then closed it.
12. **Review of 3 Dec 2026** (six independent slice reviews): one over-strong conclusion (the thread-2 decomposition,
    section 2) and a set of stale numbers and over-strong wording, corrected in this version. Numbers that changed on
    rerun: the oligoporphyrin forecast (28.2 kDa, not 25 kDa: 4.4–16× instead of 3.8–14×), the HFS N = 12 chain row
    (exact Pauli-string Lanczos), and the r_c dependence of the per-atom cutoffs. The pre-registered D6 rule was
    re-applied without an unregistered tolerance, and the everpresent-Λ limit is now also quoted at the one-sided
    threshold. Every edit, with the finding it answers, is listed in [`CHANGES.md`](CHANGES.md).

Lessons worth reusing:

- **Matched controls catch more than clever analysis.** The no-kick control, the random-pairing control and the λ = 0
  baseline each killed a false positive.
- **Pre-registration stops goalpost-moving but does not check the ruler.** Several failures came from the instrument (probe
  design, estimator, initial condition), not the hypothesis.
- **Measure noise in the detector's own band.** An instantaneous snapshot can hide entanglement that a slower readout would
  see.

---

## Not included here

Added on 7 Nov 2026 (previously listed as missing): the long-range first-law code
(`02_entanglement_equilibrium/long_range/src/`, `scripts/`, `results/`, `figures/`, with a README of what each script
produces and how it was re-checked); the HFS check scripts (`04_hfs_checks/hfs_probe_size.py`, `hfs_summarise.py`, raw
output in `out/`, and the ten original `codex` modules they import in `codex_vendored/`, unchanged, with checksums);
and the two pre-registrations `prereg_nonlocality_scan.md` and `prereg_bookkeeping_decomposition.md`.

Still missing: the plotting code for the long-range and HFS figures (drawn from the committed
CSVs/JSON); the intermediate `decomp_bumps_*.npz` files (regenerated by `decomposition_bumps.py`). Also missing are
the classical-gravity window plot and script. No licence has been chosen yet.

Also not in this repository (identified in the review of 3 Dec 2026):
- **Toy models v7, v7b and v8**: added 4 Dec 2026 as `01_rendering_toy_models/v7_v8/` (code, outputs, figures, the two
  pre-registrations and the results note); the section 1 numbers now trace to its files. Still missing: the full
  `substrate-toy-model` repository it was copied from, the earlier reports its `ERRATA.md` cites, and any written pre-registration for the v7 main run and v7b Run 1 (their readouts are described
  as pre-registered in the code docstrings only). No pre-registration covers the BMV or coloured-noise tests.
- **`coloured_noise_check.png`** (cited in `03_classical_gravity/coloured_noise_note.md`), the snippet that wrote
  `coloured_noise_thresholds.csv` and `coloured_noise_white_T_check.csv`, and the ωc = 100 slow-frame run behind the
  retracted 1.8×.
- **`phase12_cluster_boundary_sharpening.py`** (referenced by the vendored
  `04_hfs_checks/codex_vendored/phase12_cluster_boundary_mixed_ladder_ensemble.py` and `.md`; not needed by the HFS
  check scripts).
- HFS: code for the shared-disorder light-cone comparison (S1) and the Pauli-vs-dense b_n comparison quoted in
  `hfs_checks_note.md` (the 40-site chain run is now committed as `hfs_pauli_exact.py chain40`).
- `08_everpresent_lambda`: the plotting code for the committed `everpresent_lambda_desi.png` (`make_figure.py` does
  not reproduce it; `make_figure_annotated.py` is a reconstruction), the scripts behind `h1_convergence_output.txt`,
  `g3_and_quadratic_check.txt`, the tail extrapolation, the G1 check and the G2/H2-bootstrap printouts (their numbers
  were reproduced independently in the review).
- Text outputs for the folder-01 toy-model scripts and the BMV script.

## Key references

- Oppenheim, Sparaciari, Šoda & Weller-Davies, *Gravitationally induced decoherence vs space-time diffusion: testing the
  quantum nature of gravity*, Nature Communications 14, 7910 (2023), arXiv:2203.01982
- Oppenheim & Weller-Davies, *Covariant path integrals for quantum fields backreacting on classical space-time*,
  Phys. Rev. X 16, 031007 (2026), arXiv:2302.07283
- Adler & Vinante, *Bulk heating effects as tests for collapse models*, Phys. Rev. A 97, 052119 (2018),
  arXiv:1801.06857 (bulk-heating bounds and the frequency-cutoff escape for correlated noise, section 4)
- Janse et al., *Current experimental upper bounds on spacetime diffusion*, Phys. Rev. Research 6, 033076 (2024)
- Fabiano, Fujita, Matsumura & Carney, *Minimal noise in non-quantized gravity*, arXiv:2603.26075 (2026)
- Hirotani & Matsumura, *Testing classical–quantum gravity with geodesic deviation*, arXiv:2603.29230
- Angeli et al., *Probing the quantum nature of gravity through classical diffusion*, arXiv:2501.13030
- Jacobson, *Thermodynamics of spacetime*, gr-qc/9504004; Faulkner et al., arXiv:1312.7856; Casini, Huerta & Myers,
  arXiv:1102.0440
- Eisler & Peschel, J. Phys. A 50, 284003 (2017); Vodola et al., PRL 113, 156402 (2014)
- Parker et al., Phys. Rev. X 9, 041017 (2019)
- Bose et al., *A spin entanglement witness for quantum gravity*, PRL 119, 240401 (2017), arXiv:1707.06050; Marletto &
  Vedral, PRL 119, 240402 (2017), arXiv:1707.06036
- Eisler, Tonni & Peschel, J. Stat. Mech. (2019) 073101, arXiv:1902.04474; Giudici, Mendes-Santos, Calabrese &
  Dalmonte, PRB 98, 134403 (2018), arXiv:1807.01322
- Abdo et al. (Fermi GBM/LAT), Nature 462, 331 (2009), arXiv:0908.1832
- Collins, Perez, Sudarsky, Urrutia & Vucetich, PRL 93, 191301 (2004), gr-qc/0403053
- Kaloper & Mattingly, PRD 74, 106001 (2006), astro-ph/0607485
- Hackermüller et al., Nature 427, 711 (2004), quant-ph/0402146; Fein et al., Nat. Phys. 15, 1242 (2019); Pedalino et
  al., Nature 649, 866 (2026), arXiv:2507.21211
- Donadi et al., *Underground test of gravity-related wave function collapse*, Nat. Phys. 17, 74 (2021),
  arXiv:2111.13490; Chou et al. (Holometer), PRL 117, 111102 (2016), arXiv:1512.01216

Citations were gathered during the project. Author lists, journal references and arXiv identifiers were checked
against arXiv and publisher records in the review of 3 Dec 2026; check content claims before reuse.

## Licence

- Code (`*.py`, `*.sh`): MIT License, see [`LICENSE`](LICENSE).
- Text, figures, result tables and data written by this project, and the paper in `paper/`: CC BY 4.0, see
  [`LICENSE-docs`](LICENSE-docs).
- Values transcribed from published papers (e.g. the Pierre Auger tables in `07_lorentz_bounds/crpropa/data/`) remain
  attributable to their original publications, which are cited where they are used.
- How to cite: see [`CITATION.cff`](CITATION.cff).
