# UHECR bound on the long-range wiring model for 3 < α < 4

Folder: `07_lorentz_bounds/`. Files: `uhecr_longrange_bounds.py` (code), `uhecr_longrange_output.txt` (all numbers quoted here), `uhecr_longrange_bounds_table.csv` (bound vs α), `uhecr_longrange_scan_crossings.csv` (every scan crossing), `scan_results.json` (raw scan; lets the script rerun in ~30 s instead of ~1 h), `uhecr_longrange_bounds.png` (figure).

## 1. Question and result

In model B (`longrange_dispersion.py`, J_r = λ r^−α), particles are slowed by δv/c = −κ (pa/ħc)^n with n = α − 2. For 3 < α < 4, n is between 1 and 2 and not an integer. GRB photon timing alone allows grains of roughly 10²–10⁶ l_P here (an interpolation between published bounds). This note asks whether ultra-high-energy cosmic rays (UHECR) close that gap.

**Result.** The answer depends on whether there are protons at the highest energies.

- **If protons are present**, cosmic rays close the window by a wide margin. Here "present" means at least 10 % protons at 46 EeV, from sources that inject protons up to ≳10^20.5 eV. Slowing raises the photopion threshold and switches off the GZK energy losses above some energy. The resulting proton excess above 10^20.2 eV would conflict with Auger's zero events there. The largest grain allowed anywhere in 3 ≤ α ≤ 3.95 is:
  - ~10⁻⁴ l_P with species-universal coefficients;
  - ~10⁻³ l_P with parton-suppressed hadron coefficients (upper band edge 10^−2.3).
  - Caveat (4 Dec 2026): the parton-suppressed values leave out pion emission in vacuum (η_π ≈ 2.1 η_p). For the lattice this turns the 10 %-proton bound into a band and reopens larger grains (Sec. 5); the long-range model has not been rerun with it.
  
  At α = 3.0 the bound is ~10⁻¹⁴ l_P.
- **With 1 % protons** the bound is about 0.6 dex weaker. It is marginal for α ≤ 3.3: some source models give no bound at all.
- **With no protons above ~10^19.5 eV, UHECR give no bound** (a null result). Auger's composition data point this way: Auger's deep-learning X_max analysis excludes a significant light fraction above 50 EeV. Nuclei give no leading-order effect in the composite picture (Sec. 3.3). In that case the window stays at the photon-timing level.

These are semi-analytic, order-of-magnitude bounds (continuous energy losses, CMB only). They should not be read as more precise than about ±0.5 dex in log a.

## 2. Literature check: has this case been published?

I retrieved and read the following:

- **Pierre Auger Collaboration, JCAP 01 (2022) 023** (arXiv:2112.06773).
  - Hadronic sector: the paper considers "only positive LIV coefficients (δ_had > 0)", i.e. superluminal in its convention E² = m² + p² + δE^{2+n}. It reports that negative (subluminal) coefficients produce less significant changes.
  - Its n = 1, 2 hadronic bounds come from the n = 0 fit through the scaling relation δ_had,n = δ_had,0 R_cut^−n (eq. 6.4). This works formally for any n, but only for δ > 0.
  - Photon sector: the subluminal bounds δ_γ,1 > −10⁻⁴⁰ eV⁻¹ and δ_γ,2 > −10⁻⁵⁸ eV⁻² hold only for a subdominant proton component up to 10²⁰ eV.
  - The paper uses δ_A = δ_p/A^n (superposition, eqs. 6.1–6.3).
- **Maccione, Taylor, Mattingly & Liberati, JCAP 04 (2009) 022.** EFT dimension-6 (n = 2) proton and pion coefficients, both signs. Their threshold equation (4.4) is the n = 2 case of the one used here. Their results: |η_p| < 10⁻⁶ in general, and 10⁻³ in the corner where η_p ≈ η_π < 0.
- **Scully & Stecker, Astropart. Phys. 31 (2009) 220.** n = 0 (Coleman–Glashow velocity difference) only.
- **Mattingly, Living Rev. Rel. 8 (2005) 5.** GZK constraints for n = 1 and n = 2 (his n = 3, 4). For equal proton and pion n = 1 coefficients, requiring the cutoff to lie between 2×10¹⁹ and 7×10¹⁹ eV gives |f| < O(10⁻¹⁴) (from Jacobson, Liberati & Mattingly). Non-integer powers appear only for *non-systematic* (fluctuating) dispersion.
- **Martínez-Huerta & Pérez-Lorenzana, PRD 95 (2017) 063001.** A generic-n threshold equation Λ_n x^{n+2} − x + 1 = 0, said to hold "for any n", with critical value Λ_nc = (n+1)^{n+1}/(n+2)^{n+2}. The only numerical photopion example is for n = 1.
- **He & Ma, ApJ 981 (2025) 45.** Generic-n subluminal and superluminal threshold formulas for protons. Numbers are given for n = 1 only (η_p < 1.06×10⁻¹⁶, proton-only LV).
- **Liu et al., arXiv:2411.04361.** Proton-sector LV with n = 1 and n = 2.
- **Gagnon & Moore, PRD 70 (2004) 065002.** Parton-model suppression of hadron coefficients: Σ⟨x³⟩ = 0.546 % for the proton and 1.14 % for the pion at 10¹¹ GeV.

I also searched for multifractional and non-integer dispersion work. Calcagni (EPJC 2017) treats n < 1 with gravitational-wave and GRB data, not UHECR.

**Verdict on the premise.**
- Narrow sense: holds. I found no published numerical UHECR or GZK bound for *subluminal* hadronic dispersion with non-integer n. Nor did I find any treatment of this substrate model.
- Broad sense: does not hold. Generic-n kinematics have been published (Martínez-Huerta & Pérez-Lorenzana 2017; He & Ma 2025; Auger 2022 eq. 6.4 for δ > 0). What follows applies those published kinematics at non-integer n; it introduces no new method.
- My search covered the papers listed and web searches; a paper I did not find could exist.

## 3. Derivation

### 3.1 Model-B dispersion and κ(α)

Units: k = pa/ħc with a = g l_P and l_P = ħc/E_Pl, so k = gE/E_Pl is dimensionless.

From the repo, ε(k) = 2|Σ_r J_r(1 − e^{ikr})|, and E = (ħc/a) ε(k)/v₀ = pc[1 − f(k)].

The expansion Li_s(e^μ) = Γ(1−s)(−μ)^{s−1} + Σ_m ζ(s−m)μ^m/m! with μ = ik gives

Σ_r r^−α sin kr = ζ(α−1)k − C_α k^{α−1} + O(k³), with C_α = Γ(1−α) sin(π(α−1)/2) > 0 for 3 < α < 4.

Therefore:
- ε = v₀k − 2λC_α k^{α−1};
- f(k) = b kⁿ with b = κ/(n+1);
- κ_exact = 2λ(α−1)C_α/v₀.

Checks:
- At α = 3 the limit Γ(−2+δ)·sin(π + πε/2) → π/4 gives κ = λπ/v₀. This is the repo's benchmark.
- κ_exact at α = 3.75 is 0.599 for λ = 0.25. The repo's fit gives 0.478; this is the 20–23 % offset noted in the review.
- The code tabulates the **exact** f(k) with mpmath polylogarithms at 80 digits. It does not rely on the leading term alone, because near α → 4 the O(k²) velocity term competes with kⁿ. At k = 10⁻³⁰ the ratio f/(bkⁿ) is 1.0000 for α ≤ 3.75, 0.9999 at α = 3.9 and 0.9978 at α = 3.95.

### 3.2 Photopion threshold

Setup: p + γ → N + π with collinear products, pion momentum fraction y, ultra-relativistic kinematics, and first order in f. Energy conservation with E_i = p_i(1 − f_i) + m_i²/2p_i gives

4Eω = m_N²/(1−y) + m_π²/y − m_p² + D(E,y), with D = 2E²[f_p(k) − (1−y)f_N((1−y)k) − y f_π(yk)].

Unit check: D is E² times a dimensionless quantity, i.e. GeV². The threshold shift in the nucleon rest frame is D/2m_p, in GeV.

For n = 2 this is Maccione et al. eq. (4.4). It also has the structure of Martínez-Huerta & Pérez-Lorenzana eqs. (44)–(45).

**(a) Universal coefficients** (f_p = f_N = f_π = f):
- D = 2E²bkⁿ[1 − (1−y)^{n+1} − y^{n+1}] > 0.
- At y = 0.2 and n = 1.5 the bracket is 0.41.
- A slower universal substrate therefore raises the threshold. Photopion production switches off above an energy that scales as E_off ∝ g^{−n/(n+2)}.

**(b) Species-dependent coefficients implied by the model.** If every fundamental field sits on the same substrate, a hadron's coefficient is the momentum-weighted parton average, f_h(k) ≈ S_h(n) f(k) with S_h = Σ⟨x^{n+1}⟩. Gagnon & Moore give only S(2). For 0 < n ≤ 2, Jensen's inequality together with x^n ≥ x² on [0,1] gives the rigorous bracket S(2) ≤ S(n) ≤ S(2)^{n/2}:
- proton: 0.0055 ≤ S_p ≤ 0.0055^{n/2};
- pion: twice as large.

Both ends of the bracket are run.

The same structure gives:
- **Bethe–Heitler pair production**, with y_e = m_e/m_p;
- **Photodisintegration** A → (A−1) + N.

### 3.3 Heavy nuclei

**Superposition picture** (case b; this is also Auger's δ_A = δ_p/A^n): each nucleon keeps its momentum p/A. The LIV energy is additive, and D_A = 2E²[A·(1/A)f_N(k/A) − (A−1)(1/A)f_N(k/A) − (1/A)f_N(k/A)] = 0 **exactly at first order**. Photodisintegration thresholds do not move, so nuclei give no bound.

**Universal coefficients** (unphysical for composites, shown for completeness):
- At the proton-derived bounds, the giant-dipole threshold rises by 20 MeV only above 10^20.1 eV (He) to 10^20.7–20.8 eV (Fe).
- At g = 1 it would rise below 10^17–10^18.75 eV. Photodisintegration on the CMB would then be switched off, a composition-only signature.

Turning either case into a bound needs a combined spectrum + X_max fit. That was not done.

### 3.4 Rates and propagation

**Cross section.** SOPHIA total pγ cross section (Mücke et al. 2000, eqs. 11, 13–17, Table 2, App. A): ten resonances, direct Nπ and Δπ, low-energy fragmentation, and multipion terms including the diffractive term.

**Inelasticity.**
- Up to ε′ = 0.5 GeV: single-pion K(s) = ½[1 − (m_p² − m_π²)/s] (Maccione et al. eq. 4.8).
- From 0.5 to 2 GeV: log-linear rise to 0.6 (Atoyan & Dermer 2003).
- Constant above 2 GeV.

**LIV prescription.**
- "K scheme": the configuration with rest-frame energy u costs D(E, K(u))/2m_p extra.
- "Threshold scheme": a uniform shift equal to the exact minimised-threshold change. This is smaller, so it gives weaker bounds.

**Pair losses.** Chodorowski, Zdziarski & Sikora (1992) φ(κ), with the coefficients taken from CRPropa3-data `calc_pairproduction.py`. I read the code, not the 1992 paper. LIV enters as a shift of κ.

**Propagation and source model.**
- Continuous energy losses, backward RK4 (dz = 5×10⁻⁴; halving dz changes the flux by < 2×10⁻⁴).
- Planck18 cosmology, CMB at T₀(1+z), no EBL.
- Uniform sources to z = 3 with injection E^−γg exp(−E/E_cut).
- Main source model: γg = 2.4, m = 0, E_cut = 10^21.5 eV. Variants: γg = 2.1 and 2.7, (1+z)³ evolution, and E_cut = 10²¹ and 10^20.5 eV.

**Validation (Lorentz-invariant case).**

| Quantity | This code | Reference |
|---|---|---|
| Photopion loss length at 7×10¹⁹, 10²⁰, 3×10²⁰, 10²¹ eV (SOPHIA) | 683, 164, 20.5, 10.2 Mpc | Atoyan & Dermer / Stanev: 650, 154, 22.0, 14.1 Mpc |
| Same, Atoyan step approximation | 637, 153, 21.2, 12.4 Mpc | as above |
| Pair loss length | 1360 Mpc at 10¹⁹ eV, 1192 Mpc at 10^19.5 eV | — |
| Pure-proton E_1/2 | 10^19.73–19.76 eV for γg = 2.1–2.7 | Berezinsky et al. 2006: 10^19.72 |

### 3.5 Data and test statistics

**Auger** (PRD 102, 062005 (2020), Table VI):
- Exposure 60,400 km² sr yr.
- E_34 = 46 ± 3 ± 6 EeV.
- Zero events in the 10^20.25 and 10^20.35 bins.
- E_1/2 computed here from Table VI with Berezinsky's definition: 10^19.662 eV; σ = 0.058 dex (stat ⊕ 14 % energy scale).

**TA:**
- SD E_1/2 = 10^19.79 ± 0.04 (PoS ICRC2019 298, taken from a search-result excerpt, not the full text);
- 21 % energy scale;
- 16-year cutoff 10^19.83 ± 0.03 (arXiv:2510.02740).

**Criteria:**
1. **Count test.** The proton component is normalised to a fraction f_p of the 10^19.65 bin (373 events). The LIV-induced excess over the Lorentz-invariant prediction in the bins from 10^19.75 to 10^20.35 is tested with a Poisson likelihood ratio, excluded at TS ≥ 2.71 (one-sided 95 %). Cases: f_p = 1, 0.1 (the upper end of Auger's "≤ ~10 % above 10^19.3", as quoted in Auger 2022 from PRD 90 122006), and 0.01.
2. **Pure-proton E_1/2 shift.** The shift must stay within 2σ (Auger 0.116 dex, TA 0.184 dex).

**Uncertainty band in the figure:**
- all source variants, both λ values, and (for case b) the S bracket;
- an energy-scale term of ±(n+2)/n × 0.057 dex;
- the upward scheme systematic (threshold scheme minus K scheme, up to +0.23 dex for f_p = 0.1). The cross-section systematic (Atoyan minus SOPHIA) is at most 0.04 dex.

## 4. Results

log₁₀(a/l_P) upper limits, λ = 0.5 (main source), from `uhecr_longrange_output.txt`:

| α | GRB timing (indicative) | Auger photons, if protons reach 10²⁰ eV | universal, pure p | universal, 10 % p [band] | parton, pure p | parton, 10 % p [band] | parton, 1 % p |
|---|---|---|---|---|---|---|---|
| 3.00 | −0.77 | −11.69 | −15.36 | −14.42 [−14.66, −13.62] | −13.05 | −12.11 [−13.51, −11.31] | −11.18 (12/24 variants: no bound) |
| 3.25 | 2.50 | −7.43 | −10.72 | −10.01 [−10.20, −9.31] | −8.89 | −8.18 [−9.07, −7.47] | −7.40 (4/24) |
| 3.50 | 4.64 | −4.67 | −7.64 | −7.10 [−7.27, −6.48] | −6.12 | −5.59 [−6.14, −4.96] | −4.90 |
| 3.75 | 6.09 | −2.81 | −5.55 | −5.10 [−5.26, −4.54] | −4.26 | −3.81 [−4.12, −3.24] | −3.18 |
| 3.95 | 6.85 | −1.87 | −4.40 | −4.04 [−4.21, −3.49] | −3.23 | −2.86 [−3.07, −2.32] | −2.29 |

Weakest values over 3 ≤ α ≤ 3.95, all at α = 3.95 (central λ = 0.5 / central λ = 0.25 / upper band edge):
- universal: pure p −4.40 / −4.26 / −4.07; 10 % p −4.04 / −3.90 / −3.49; 1 % p −3.46 / −3.32 / −2.55;
- parton: pure p −3.23 / −3.08 / −2.89; 10 % p −2.86 / −2.72 / −2.32; 1 % p −2.29 / −2.14 / −1.38.

The pure-proton E_1/2 criteria are 0.0–0.7 dex weaker than the pure-proton count test. Auger and TA give the same values to 0.01 dex, because E_1/2 jumps discontinuously once photopion losses switch off.

The "Auger photons" column applies the repo's interpolation method to Auger's subluminal-photon results. The characteristic energy E*_n = (m_e²/|δ_n|)^{1/(n+2)} is interpolated log-linearly between n = 1 (1.38×10¹⁷ eV) and n = 2 (4.0×10¹⁷ eV). This column is indicative, and conditional on protons to 10²⁰ eV.

## 5. Cross-checks against the integer-n literature

**n = 1 (α = 3), universal.** This work gives log g < −15.36 (pure p) and −14.42 (10 % p), for λ = 0.5. For comparison:
- The Martínez-Huerta & Pérez-Lorenzana critical Υ₁ = 1.67×10⁻⁴⁵ eV⁻¹ converts to log g = −15.82. Their criterion is threshold-only, at ω = kT.
- The Jacobson–Liberati–Mattingly |f| < O(10⁻¹⁴) converts to log g < −13.77. Their criterion is looser: the cutoff only has to lie in 2–7×10¹⁹ eV.

This work falls between the two, which is consistent.

**n = 2, nearest-neighbour lattice: not reproduced.** The repo's `grain_bounds.py` row "η_p ≈ η_π < 0, |η| < 10⁻³ → 0.11 l_P" is Maccione et al.'s corner result converted with a = √(12|η|) l_P. The conversion itself is correct.
- My calculation gives a very different answer. In the same kinematics (their eq. 4.4), η_p = η_π = −10⁻³ switches photopion production off at all energies ≥ 10^19.4 eV: the loss length is infinite at 10^19.4–10^20.0 eV.
- With protons present, my bound is |η| < 1.4×10⁻⁸ (pure p) to 7.5×10⁻⁸ (10 % p) for universal coefficients, i.e. log g < −3.39 to −3.02. With parton suppression it is log g < −2.25 to −1.89.
- Maccione et al. say this corner lies at the edge of their simulation grid. They attribute their allowed GZK-like feature to protons above 10^19.85 eV that "lose energy dramatically". I cannot identify the source of that behaviour from the paper.
- **This discrepancy is unresolved.** Until it is resolved, the repo's lattice "0.1 l_P" UHECR row should be treated as unverified. If my treatment is correct, that row is conservative by about three orders of magnitude in a.
- **Resolved for exactly equal coefficients (4 Dec 2026; re-checked and narrowed the same day, `maccione_check.py`, output `maccione_check_output.txt`).** Their pion vacuum-Cherenkov threshold, Eq. 18 as printed (confirmed against the arXiv text), has the denominator η_p(y² − 3y + 3) − η_π y²(2y + 1). Collinear energy conservation with their own dispersion relations gives η_p(y² − 3y + 3) − η_π y², without the (2y + 1); this expanded form agrees with exact, unexpanded kinematics (60 digits, bisected threshold) to 0.001 in log₁₀ p for η_p > 0 and for η_π < η_p < 0. For exactly equal negative coefficients the bracket is η·3(1 − y) < 0, so p → p + π is forbidden at every energy, while the printed form allows it above 10^19.51 eV (η = −10⁻³) to 10^20.26 eV (η = −10⁻⁶). Photopion production on the CMB is pushed to the Wien tail there: for equal η = −10⁻⁵ it needs photons above about 2.6×10⁻³ eV, and for η ≤ −10⁻⁴ above 3×10⁻³ eV (2×10⁻⁴ of CMB photons; 1×10⁻⁷ above 5×10⁻³ eV), so attenuation is suppressed by orders of magnitude, not switched off exactly; no propagation run quantifies this. **What this does not show.** (a) The printed form does not reproduce their quoted feature: at η = −10⁻³ it puts the cutoff at 10^19.51 eV, not their 10^19.85 eV. (b) Their corner is "nearly equal", and just off the diagonal correct kinematics give genuine pion emission: for η_p = −10⁻³ and η_π = η_p(1 + d) the threshold is 10^20.55, 10^20.06, 10^19.83 and 10^19.60 eV at d = 0.01, 0.1, 0.3 and 1. So a physical GZK-like feature near 10^19.85 eV exists for η_π ≈ 1.3 η_p, and their corner may stand for unequal coefficients. Verdict: the (2y + 1) factor is an error, and their result cannot be applied to exactly equal coefficients; whether it caused their corner, or whether the corner is real for η_π somewhat more negative than η_p, cannot be decided without their code. What this means for the lattice is in the next bullet: a lattice does not give hadrons equal coefficients.
- **Pion emission for the parton-composite lattice (4 Dec 2026, `parton_vc_check.py`, output `parton_vc_check_output.txt`, scan `parton_vc_scan.csv`, figure `../figures/uhecr_lattice_pion_vc.png`).** A lattice gives every fundamental field η = −g²/12, but a hadron's coefficient is S_h η with S_h = Σ⟨x³⟩ (Gagnon & Moore Eq. 24, Table II at 10¹¹ GeV): S_p = 0.546 %, S_π = 1.14 %, so η_π = 2.09 η_p. Row by row the ratio is 2.07 (gluons), 2.11 (light quarks) and 2.05 (heavy quarks), so any split of the coefficient between quarks and gluons gives 2.05–2.11; a naive-fermion versus scalar discretisation, which would give quarks and gluons different coefficients, does not move it. This is far off the diagonal, and correct kinematics give pion emission above p_VC = 10^19.67 (a/l_P)^−1/2 eV, with the pion taking 89 % of the momentum at threshold (expanded and exact thresholds agree to 0.001 dex at a = l_P). The scan of Sec. 4 did not include this. Adding it as a hard ceiling (emission rate taken as effectively infinite above threshold, as Maccione et al. do) to the same propagation, main source model, gives (log₁₀ a/l_P): pure protons excluded from −2.12 (was −2.22); above −0.51 the proton excess vanishes, but every point there predicts no protons in bins where Auger records events (deviance > LI + 4), so pure protons stay excluded throughout. With 10 % protons the exclusion is a band, −1.79 to −0.85 (0.016–0.14 l_P), and larger grains are allowed again because the ceiling removes the protons before they show an excess; with 1 % protons nothing is excluded. Re-entering the emitting protons at 11 % of p_VC ('pileup') instead of removing them changes nothing visible. Not included: the photons and neutrinos produced by pion emission (photons are slowed about 67 times more than pions and 140 times more than protons here, S_γ = 76.9 %, so the universe could be transparent to them, and Auger's photon limits might then close the reopened range: untested); a finite emission rate just above threshold, which would soften the ceiling; moments at scales other than 10¹¹ GeV (no parton-distribution grids could be downloaded here); and the same correction for the long-range model's parton-suppressed bounds (Sec. 4 table), which has not been rerun.
- **Photons and nuclei in the reopened range (4 Dec 2026, `vc_photons_nuclei.py`, output `vc_photons_nuclei_output.txt`, scan `vc_photons_scan.csv`; order of magnitude).** (i) The emitted pions still decay: exact collinear energy balance at the pion momentum gives positive margins (keV at 0.14–10 l_P, ≥ 36 eV up to 10^2.64 l_P) for π⁰ → γγ, π⁺ → μ⁺ν and μ → eνν, for muon and neutrino coefficients anywhere in 0.3–1 (not in Gagnon & Moore's table); Lorentz-invariant decay lengths are km to mpc, so even a much slower rate decays them well inside a Mpc. (ii) Photons (S_γ = 76.9 %) are slowed more than electrons (71.6 %), which lifts the pair-production threshold: on the CMB plus EBL (Domínguez 2011; Franceschini 2008 agrees to within a factor ~40 in the far tail, same conclusion) the attenuation length above 20 EeV is ≥ 130 Mpc at 0.14 l_P and ≫ the Hubble distance above ~0.3 l_P; at 10 EeV and 0.14 l_P it is still 1.5 Mpc. No radio background is included; the shifted thresholds (≥ 10⁻⁴ eV) are far above radio energies. (iii) Photons: one third of the emitted pions are π⁰, each giving two photons with energies uniform up to the pion energy (89 % of the proton's). With the scan's normalisation (10 % of Auger's 10^19.65 bin as protons in the model without emission) the predicted photon fraction exceeds Auger's SD limits (1.6 / 1.2 / 3.2 % above 10 / 20 / 40 EeV, arXiv:2209.05926) by a factor 1.1–4 at every grid point from 0.14 l_P to 10^2.7 l_P; anchoring the protons at 10 % of the 10^19.05 bin instead gives 2–14. With 1 % protons the ratio is ≤ 0.4 (46-EeV anchor) or ≤ 1.4 (10-EeV anchor). So the reopened range is excluded for 10 % protons, but by factors that an order-of-magnitude treatment cannot make robust (π⁰ share, photon spectrum, detection efficiency for a non-E⁻² spectrum, z = 0 attenuation). Photons from charged pions and from nuclei would only add. (iv) Nuclei, superposition with binding and Fermi motion ignored: threshold A·p_VC = 10^(19.674 + log A) (a/l_P)^−1/2 eV. Auger's 6 events at 10^20.1–20.2 eV need A·p_VC above 10^20.1 eV: a ≲ 10^2.64 l_P for iron, 10^2.04 silicon, 10^1.44 nitrogen, 10^0.35 helium (±0.11 for the 14 % energy scale). Auger's deep-learning X_max analysis calls the composition "rather heavy" and excludes a large light fraction at 50–100 EeV, but gives no ⟨lnA⟩ I could use, so the iron value is the composition-independent edge. This bound needs no proton component, unlike everything above. The same nuclear and photon checks have not been made for the long-range model.
- **How far photopion losses are suppressed for exactly equal coefficients (same script, block [4]).** Energy-loss length on the full CMB (Planck spectrum, SOPHIA): at 10^19.75 / 10^20 eV it is 2.2×10³ / 164 Mpc without LIV, 3.3×10³ / 1.8×10³ Mpc for η = −10⁻⁶, 1.5×10⁵ / 6.6×10¹² Mpc for η = −10⁻⁵, and beyond double precision for η ≤ −10⁻⁴ (3.4×10⁸ Mpc at 10^19.5 eV). The Hubble distance is 4.4×10³ Mpc, so for |η| ≥ 10⁻⁵ photopion losses are effectively absent above 10^19.75 eV; the Wien-tail photons that maccione_check.py counts do not make up for their small number.
- **Full propagation with all vacuum-emission channels (5 Dec 2026, `crpropa/`, report `crpropa/crpropa_liv_report.md`, figure `../figures/uhecr_lattice_crpropa_bounds.png`).** The pion is not the first channel: with S_γ = 76.9 % and S_e = 71.6 %, N → Nγ (10^19.038 (a/l_P)^−1/2 eV, photon share 0.674 at threshold) and N → Ne⁺e⁻ (10^19.046) open 0.64 dex below pion emission (10^19.674), and e → eγ opens at 10^18.044 (Gagnon & Moore Sec. V C use these channels for this case). Because every threshold depends only on energy and propagation only lowers it, emission acts at injection: CRPropa 3.3.1 propagated p, He, N, Si and Fe (3.0 M primaries, Lorentz invariant), and the lattice was applied in post-processing (nuclei above threshold split into nucleons, which cool instantly; photons propagated with a Breit–Wheeler-at-(s − Δ) attenuation, Δ = ξE⁴(S_γ − S_e/4), on CMB + URB + EBL). Validation: reweighting vs brute-force Monte Carlo within 3 %; Lorentz-invariant photon survival within −7 % to +2 % of CRPropa's EMPairProduction. Persistent bounds (main source; six source models × ±14 % energy scale): pure protons a ≲ 10^−4.0 l_P (−4.5 .. −3.1), 10 % protons 10^−3.2 (−3.6 .. −2.6), pure iron 10^−3.2 (−3.9 .. −2.4), 10 % iron 10^−2.4 (−3.2 .. +1.9); photon-limited throughout. Not included: the photopion threshold shift during propagation, which this note's block [4] shows is ≤ ~10 % on loss lengths below the photon threshold (so it matters little with all channels, but strongly for a pion-only model, which is why the CRPropa pion-only variant does not replace the semi-analytic scan); the above-threshold emission spectrum; coherent emission by nuclei.
- **Revised again 5 Dec 2026: exact pair-production threshold and source-cutoff scan (`crpropa/crpropa_followup_report.md`).** The bullet above uses the γγ → e⁺e⁻ threshold shift at an even e⁺e⁻ split, Δ = ξE⁴(S_γ − S_e/4). Minimising 4Eε ≥ m²/u + ξE⁴[S_γ − S_e(1 − 3u)] over u = y(1 − y) gives the exact threshold: above ~10^17.4 (a/l_P)^−1/2 eV the minimum is at an uneven split and Δ → ξE⁴(S_γ − S_e), 0.090 × the even-split value. Re-analysis of the same propagation: pure protons a ≲ 10^−3.4 l_P (−4.0 .. −2.6), 10 % protons 10^−2.5, pure iron 10^−2.6 (−3.4 .. −1.9), 10 % iron 10^−1.8; with Lorentz-invariant absorption the photon bound largely disappears (pure protons 10^−2.5 from the spectrum shape). A scan of 45 source models shows the bound following the rigidity cutoff (pure protons, γ = 2.4: 10^−2.2 for 10^20 V, 10^−1.4 for 10^19 V) down to the threshold floor 2[19.038 − (19.65 − log10 A)]. The photon-limited bound requires S_γ > S_e; a lattice fermion/boson coefficient ratio above 1.09 would open γ → e⁺e⁻ instead.
- **Revised 5 Dec 2026 (evening): threshold floor and spectrum viability (`crpropa/crpropa_followup_report.md` §4).** The observed particles must be below their own lowest emission threshold: log10(a/l_P) < 2[19.0376 − log10 E + log10 A]. With the 6 Auger events at 10^20.1–10^20.2 eV and the −14 % energy scale this gives −2.01 (p) .. +1.49 (Fe): a ≲ 10^1.5 l_P for any composition up to iron, the quoted headline, and ≲ 10^−2.0 l_P if the events include protons. A spectrum check fixed in advance (Poisson deviance above 10^19.5 eV, Monte Carlo p ≥ 0.003) rejects the main source model for p, He and Fe at 100 %. Over viable models the full-propagation bounds are: pure protons 10^−2.2 (best fit; 10^−3.7 .. 10^−2.0), He 10^−2.2, N 10^−3.2, and pure iron 10^+1.4 (one viable model, equal to the floor).
- **Revised 6 Dec 2026: mixed-composition fit (`crpropa/mixed_fit_report.md`).** Spectrum (≥ 10^18.7 eV) and ⟨Xmax⟩, σ(Xmax) fitted with five injected species at free fractions, γ, rigidity cutoff and energy scale profiled (875 source models), with the lattice term applied at the source and the exact pair threshold. EPOS-LHC: Lorentz-invariant best fit γ = 1.0, log R = 18.85 (Auger's combined fit: 0.96, 18.68); no lattice term improves it; the profile likelihood excludes a ≳ 10^−0.4 l_P (crossing −0.44; −0.82 .. −0.37 across variants with acceptable fits; Sibyll 2.1 and QGSJetII-04 −0.9 with poor fits).

## 6. Validity regime and assumptions

**Kinematics and composition model:**
- First order in f; collinear threshold kinematics.
- The Lorentz-invariant cross section is shifted, not recomputed. Maccione et al. argue that neglecting LV in the matrix element is conservative.
- Proton = a parton sum with momentum-fraction scaling. f_h = S·f is exact only for a pure power law.
- The photon dispersion is ignored for CMB photons (k ~ 10⁻³¹ g).

**Propagation:**
- Continuous energy losses rather than Monte Carlo. A proton undergoes only 1–10 photopion interactions, so stochastic effects are not captured.
- CMB only; EBL, magnetic fields, and nearby-source discreteness are neglected.

**Data and sources:**
- The proton fraction is assumed fixed at 46 EeV.
- Source protons are assumed to extend to ≥ 10^20.5 eV. With E_cut = 10^20.5 eV the bounds weaken by 0.1–0.3 dex (γg = 2.7: up to 0.23 dex; (1+z)³ evolution: up to 0.13 dex stronger).
- If sources cut off protons at a few EeV, which is the Auger combined-fit picture, there is no bound.

**Range of α:** 3 ≤ α ≤ 3.95. At α = 4 the dispersion has a k³ ln k term. The lattice n = 2 values above are the nearest comparison.

**Naturalness:** the Collins et al. argument in the README still overrides all of these bounds.

## 7. What remains open

1. Composition is the deciding input.
   - Auger's deep-learning X_max analysis (PRL 134, 021001 (2025)) excludes a significant light fraction above 50 EeV. It also excludes the suppression being caused by protons interacting with the CMB.
   - If that holds, cosmic rays give no bound for any α in this model, and 3 < α < 4 remains limited by photon timing only.
   - AugerPrime's proton-fraction measurements above 10^19.6 eV would decide it.
2. A combined spectrum + X_max fit with the modified photodisintegration is not done. It would be needed for universal-coefficient nuclei, and for proton fractions near 1 %.
3. The n = 2 discrepancy with Maccione et al. (Sec. 5).
4. A Monte Carlo propagation (CRPropa or SimProp) with the D(E, y) kinematics would replace the continuous-loss treatment.

## References (all retrieved and read for this note)

- Pierre Auger Collaboration, JCAP 01 (2022) 023, arXiv:2112.06773.
- Pierre Auger Collaboration, PRD 102, 062005 (2020).
- Pierre Auger Collaboration, PRL 134, 021001 (2025), arXiv:2406.06315.
- Maccione, Taylor, Mattingly & Liberati, JCAP 04 (2009) 022.
- Scully & Stecker, Astropart. Phys. 31 (2009) 220.
- Mattingly, Living Rev. Relativ. 8 (2005) 5.
- Martínez-Huerta & Pérez-Lorenzana, PRD 95, 063001 (2017).
- He & Ma, ApJ 981 (2025) 45.
- Liu et al., arXiv:2411.04361.
- Gagnon & Moore, PRD 70, 065002 (2004), hep-ph/0404196.
- Mücke et al., Comput. Phys. Commun. 124 (2000) 290, astro-ph/9903478.
- Atoyan & Dermer, ApJ 586 (2003) 79, astro-ph/0209231.
- Berezinsky, Gazizov & Grigorieva, PRD 74 (2006) 043005, hep-ph/0204357.
- Telescope Array SD spectrum, arXiv:2510.02740.
- CRPropa3-data `calc_pairproduction.py` (GitHub).

The TA E_1/2 value comes from a search-result excerpt of PoS(ICRC2019)298; the full text was not retrieved.
