# Coloured-noise entanglement test: run, verification, and what it shows

> **Superseded in part (banner added 3 Dec 2026).** The "Reading" below states the October instantaneous-snapshot
> conclusion (high-pass noise can block entanglement at a low-frequency level up to 100× below the white-noise
> estimate). That conclusion was replaced on 7 Nov by the converged slow-frame analysis:
> `coloured_noise_slowframe_converged.py`, output `coloured_noise_slowframe_converged_output.txt`. With the state
> prepared in the slow (detector-bandwidth) variables and a detectable-entanglement criterion (5–20 % of the noiseless
> maximum, chosen post hoc), blocking requires noise at the oscillator frequency of 0.66–0.93× the white-noise
> threshold for ωc = 30–100, 0.75–1.4× for ωc = 10 and 1.06–3.3× for ωc = 3. See README section 3 and Corrections
> items 4 and 8. The figure `coloured_noise_check.png` cited below is not in the repository, and no committed script
> writes `coloured_noise_thresholds.csv` or `coloured_noise_white_T_check.csv` (their values match
> `coloured_noise_scaling.py` and the converged 'oct' jobs).

Scripts: `03_classical_gravity/coloured_noise_entanglement.py` and `coloured_noise_scaling.py` from
`substrate_archive_2026-10-25.zip`, run unchanged. Checks and the slow-frame analysis use the scripts' own functions.
Figure: `coloured_noise_check.png`. Tables: `coloured_noise_thresholds.csv`, `coloured_noise_white_T_check.csv`.

## Model (as in the script)

Two oscillators (m = ω = ħ = 1) in their ground states, coupled by H_int = λ x₁x₂ (gravity-like, λ = 0.02 or 0.005).
Each mass feels an independent classical force: either white (spectral level S₀), or high-pass
S(Ω) = S₀ Ω²/(Ω² + ωc²), made exactly by a first-order filter F = η − ωc y, dy = −ωc y dt + dη.
The system is linear-Gaussian, so the covariance is propagated exactly (Van Loan discretisation, dt = 0.02, T = 600).
Entanglement is measured by the log-negativity E_N.

## Benchmark against the literature

Fabiano, Fujita, Matsumura & Carney, "Minimal noise in non-quantized gravity", arXiv:2603.26075 (2026) (verified via
the arXiv API and the PDF). Their Eq. (25): entanglement is generated if Γ₁ + Γ₂ < √[(Γ₁ − Γ₂)² + 4Γ₁₂² + 16g²],
with Γ_a = d⟨p_a²⟩/dt / p_{a,0}², g = α_G/(p_{1,0}p_{2,0}), and interaction −α_G (x₁ − x₂)².

In the script's units: λ = 2α_G, p₀ = 1, Γ = S₀, so for equal uncorrelated noise the condition is **S₀ < λ**.
The paper's bound is an initial-rate (t = 0) condition.

## Results

1. **The script reproduces the paper.** No noise gives max E_N = 0.0200. The white-noise threshold, defined as
   "E_N stays zero for all t ≤ T", is S₀ = λ for both λ, and threshold/λ = 0.9999 (bisection resolution) for every
   T = 5, 30, 300, 600, 1200. So the all-time threshold equals the paper's initial-rate threshold.
2. **High-pass noise.** The level S₀ needed to block entanglement, k = S₀/S₀,white:

   | ωc | k_crit | k_crit/ωc | noise at ω = 1, relative to the white threshold |
   |---|---|---|---|
   | 3 | 2.58 | 0.86 | 0.26 |
   | 10 | 8.89 | 0.89 | 0.088 |
   | 30 | 28.6 | 0.95 | 0.032 |
   | 100 | 98.5 | 0.99 | 0.0099 |

   k_crit ∝ ωc^1.04, the same for λ = 0.02 and 0.005, unchanged at T = 2400 and at dt = 0.01.
3. **What sets the threshold.** Not the noise at the oscillators' own frequency, which is 1–26 % of the white
   threshold at blocking. Instead it is the fast momentum jitter: the filter variable y has stationary variance
   S₀/(2ωc), and blocking sets in once this reaches about λ/2 (in zero-point units, k/ωc → 1). This jitter is directly
   visible as excess ⟨p²⟩.
4. **The threshold depends on detection bandwidth (my analysis, not in the script).** Define p̃ = p − y. From the
   script's equations, dp̃ = (−x − λx₂)dt contains no noise at all (numerically 1.4×10⁻¹⁰ per step, against 0.016
   for p), and [x, p̃] = i. p̃ is approximately what a momentum detector averaging over times longer than 1/ωc
   reads. In (x, p̃) the blocking level is about twice as high (k_crit/ωc = 1.35, 1.61, 1.85, 1.98 for ωc = 3–100).
   It still grows with ωc only because the script starts p in vacuum with the filter already stationary, which puts
   the jitter into p̃ at t = 0.

## Reading

- For white noise, the toy model is an exact numerical check of Fabiano et al.'s Eq. (25).
- For noise that is quiet at low frequencies, a bound on the force noise at the oscillator frequency alone would
  not establish entanglement. The paper's conservative numerical estimate is stated for noise "sufficiently flat in
  frequency". High-pass noise can block entanglement at a low-frequency level up to 100× below that estimate, provided
  it deposits a momentum-variance excess of order λ/2.
- The paper's general criterion uses d⟨p²⟩/dt at t = 0, which for this filter equals the full high-frequency level
  S₀. So it is not contradicted; the caveat applies to how the noise is measured.
- None of this is specific to a substrate idea. It is standard open-quantum-systems physics about how noise bounds in
  gravity-mediated-entanglement tests must be measured. I have not searched the literature for whether the
  bandwidth point has been made before; treat it as unverified for novelty.

## Limitations

- Single-pole filter only.
- Independent noise on the two masses (no correlated β term, which the paper shows aids entanglement).
- Equal oscillators at the same frequency.
- The noise is put in by hand, not derived from a consistent classical-gravity model (Galilean invariance, average
  Newtonian force, etc., are not imposed).
- One initial-condition choice for the slow frame.
- λ enters only through ratios; real gravitational couplings are many orders of magnitude smaller.
