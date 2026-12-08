# Substrate Toy Model: Research Plan

> **Historical document (note added 3 Dec 2026).** The "gravity-like locality" below, and the v6 sanity target
> "locality ~ −0.7", come from the mismatched-time bug in v3–v5 and `run_14`/`run_18` (README Corrections item 1,
> `01_rendering_toy_models/NOTE_v5.md`). v6 computes a time-matched reference, so a v6-vs-v5 locality comparison would
> fail by design. The same applies to the "gravity-like locality" statements reported on 16 Oct.

## Where we are
- v1 to v5 (exact simulation, 10 qubits): both rendering modes show gravity-like locality (nearby distances change more after an energy kick).
- With an equal +0.05 energy kick, one-way and write-back respond almost identically.
- 14 and 18 qubits: no consistent gap between modes; differences look like noise (only 2 seeds).
- v6 written (quimb tensor network, up to ~34+ qubits), not yet run.

## Phase 1: Run v6 locally (this week)
1. pip install quimb numpy scipy matplotlib
2. Sanity check: run N=10 and confirm v6 roughly matches v5 (stability ~0.17 / 0.22, locality ~-0.7).
3. Run SIZES = 10, 18, 26, 34 with SEEDS = 4. Note runtime per size.
4. Accuracy check: rerun one size at MAX_BOND 32 and 128. If results shift a lot, raise the bond dimension.

## Phase 2: Decide the question (before looking at more data)
- Success criterion: a stability or locality gap between modes that GROWS with N and exceeds seed-to-seed error bars.
- Failure criterion: gap stays within noise up to ~34 qubits -> the modes are indistinguishable with this observable.
- Fix the information -> distance mapping now; do not tune it after seeing results.

## Phase 3: Strengthen the statistics
- At least 10 seeds per size; report mean +/- standard error.
- Plot gap vs N with error bars.
- Vary MAX_RANGE (2, 4, 8) to make sure write-back results aren't an artefact of the locality cap.

## Phase 4: Gravity check
- Compare distance-change vs distance against a 1D/2D linearised-gravity expectation (Newtonian-like falloff).
- Look for a systematic deviation: candidate for the correction term epsilon * C[rho].

## Phase 5: Better observables (if Phase 2 says 'indistinguishable')
- Entanglement entropy of regions vs boundary size (area-law check, Ryu-Takayanagi analogue).
- Time to re-stabilise after a kick (relaxation time), compared between modes.
- Response to two kicks at once (does 'attraction' appear?).

## Phase 6: Publish
- GitHub repo: v1-v6, plots, this plan, honest README (idea, what was found, limits).
- Learning path alongside: Van Raamsdonk (1005.3035) -> Jacobson (gr-qc/9504004) -> Swingle (0905.1317) -> Cao/Carroll/Michalakis (1606.08444).

## Still open
- Permanent name for 'the substrate'.
- Holographic boundary in an expanding universe; nature of time; why gravity alone is geometric.
