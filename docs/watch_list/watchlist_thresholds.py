"""
Watch-list thresholds: what an experiment must reach to close the two open windows of substrate-gravity-tests.

Branch A (README section 3, "classical rendered output").
  A1  Oppenheim et al. CQ gravity, ultra-local discrete model, and
  A2  non-local continuous model: the Janse et al. figure of merit FOM_D2 = S_a * N (m^2 s^-3)
      (Janse et al., PRR 6, 033076 (2024), Eq. 3; N = number of nuclei; S_a = sigma_a^2 Delta T).
      The upper bound on D2 is linear in FOM_D2 (Janse Eqs. 1-3; Oppenheim et al. Eqs. 46-47), so the window closes when
          FOM_D2 <= FOM_ref * (lower bound) / (upper bound at FOM_ref).
      Two calibrations are used and both reported:
        (J) Janse Eqs. 4-5: upper 1e-16 (discrete) / 1e-24 (non-local) at FOM_ref = 0.298 m^2 s^-3 (Gisler '22, Janse Table I)
        (O) Oppenheim et al. Eqs. 46-47: upper 1e-1 kg s / 1e-9 kg^2 s m^-1 at FOM_ref = 1e14 m^2 s^-3 (Cavendish inputs,
            as evaluated by Janse et al.)
      Lower bounds (from matter-wave coherence): discrete l_P^3 m_P D2 >= M/lambda, non-local l_P^2 D2 >= M^2/(R lambda)
      (Oppenheim et al. Eqs. 46-47). Values: Oppenheim's inputs (M = 1e-24 kg, R = 1e-9 m, lambda = 10/s -> 1e-25, 1e-40),
      Janse Eq. 5 (1e-35 for non-local; NOT reproducible from Eq. 47 with any input quoted in either paper), and the
      Pedalino et al. 2026 sodium-cluster inputs re-evaluated here (M = 170 kDa, tau = 12.3 ms, unexplained visibility
      loss <= 22 %, as in 05_information_noise/information_noise_bounds.py).
      The window can also be closed from below: a matter-wave experiment with mass M and coherence time tau raises the
      lower bound to M*tau (discrete) or M^2*tau/R (non-local); it closes the window when this exceeds today's upper bound.
  A3  Model-independent "non-entangling" threshold (Fabiano, Fujita, Matsumura & Carney, arXiv:2603.26075, Eq. 26):
      gravity between equal masses at separation d is entangling if the excess force noise
          S_FF,e (their convention: d<p^2>/dt, summed over both masses) < 4 G hbar m^2 / d^3.
      Converted to the repo's one-sided PSD convention (S_one-sided = 2 d<p^2>/dt, as in nonint_checks.py) per mass:
          S_a(one-sided, per mass) < 4 G hbar / d^3       (mass-independent)
      Angeli et al. (arXiv:2501.13030, Eqs. 147-150) give the same scaling; their Gamma_G = pi omega_G^2/(12 beta^3 Omega)
      converts to S_a(one-sided) = 4 hbar Omega Gamma_G / m = 2 G hbar / d^3 for touching spheres (checked below).
      Rules out CQ gravity only if CQ gravity is assumed non-entangling (Fabiano et al., Sec. III A).
  A4  CQ-specific minimum noise (Fabiano et al. Eq. 45): S_FF,e >= 8 sqrt(5) G hbar m^2 / (15 pi l^3), l = UV cutoff,
      identified with the size of the test body. Observing less noise rules out this CQ form without the non-entangling
      assumption, but the level depends on l (l^-3), which the theory does not fix.
  A5  Gravity-mediated entanglement (Bose et al. 2017; Marletto & Vedral 2017): the repo's toy (bmv_classical_vs_quantum.py)
      at m = 1e-14 kg, dx = 250 um, closest approach 200 um, t = 2.5 s: entangling phase and the dephasing ceiling 0.03/s.

Branch B (README section 4, information-dependent noise; repo conventions from 05_information_noise/).
  B1  Whole-body reading, matter-wave interferometry: Lambda_lim = -ln(1-delta) / (I tau (1 - exp(-dx^2/4 r_c^2))).
  B2  Whole-body reading, force noise of an isolated body (one-sided S_F = Gamma hbar^2 / r_c^2, Gamma = Lambda I):
          Lambda_lim = S_a m^2 r_c^2 / (I hbar^2)     (I = N atoms for D2, S/k_B for D1)
      D1 needs a warm body: Debye entropy per atom at T << theta_D is (4 pi^4/5)(T/theta_D)^3.
  B3  Local per-atom reading with a high-frequency cutoff f_c (model B, independent per atom, Debye solid): the heating
      that a cryogenic calorimeter must bound to exclude the ceiling-level rate for a given f_c.
  Reference rates (dimensional, from decision_space.py): gravity-strength per Na atom 2.6e-13 (nuclear radius) to
  4.9e-18 (atomic radius) /s; Hubble rate 2.27e-18 /s. The model predicts no rate, so "closing" is not defined; the
  table gives the reach needed to move today's ceiling by 10x, 100x, and to the gravity-strength reference.

Units: SI throughout. Run from any directory; it imports the repo's 05_information_noise modules from REPO below and
writes watchlist_thresholds.csv and watchlist_thresholds_output.txt to the current directory.
"""
import os, sys, csv
import numpy as np

REPO = os.environ.get("SGT_REPO", os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")))
sys.path.insert(0, os.path.join(REPO, "05_information_noise"))
import nonint_checks as nc                     # noqa: E402
from information_noise_bounds import lambda_int, ceilings   # noqa: E402
from decision_space import references          # noqa: E402

G, HBAR, KB, U = 6.67430e-11, 1.054571817e-34, 1.380649e-23, 1.66053907e-27
ROWS, OUT = [], []


def say(s=""):
    OUT.append(s); print(s)


def row(**k):
    ROWS.append(k)


# ------------------------------------------------------------------ A1/A2: Janse figure of merit
FOM_GISLER, FOM_CAV = 0.298, 1e14                                   # Janse Table I; Cavendish inputs (Janse text)
FOM_TABLE = {"Asenbaum '17 (atom interferometer, relative)": 2.41e-11, "Armano '18 LISA Pathfinder (differential)": 1.78e-5,
             "Gisler '22 nanowire (best direct, on Earth)": 0.298, "Fuchs '24 levitated magnet": 5.92,
             "Westphal '21 mg torsion pendulum": 1.15e4}            # Janse Table I
UPPER = {"discrete": {"J": (1e-16, FOM_GISLER), "O": (1e-1, FOM_CAV)},
         "nonlocal": {"J": (1e-24, FOM_GISLER), "O": (1e-9, FOM_CAV)}}


def pedalino_lower():
    """CQ lower bounds from the Na-cluster interferometer (repo inputs)."""
    e = [c for c in ceilings() if c["key"] == "na"][0]
    M = e["mass"] * U
    lam = -np.log(1 - e["delta"]) / e["tau"]                       # largest decoherence rate compatible with the data
    R = (M / 970.0) ** (1 / 3)                                       # R ~ V^(1/3), sodium 970 kg/m^3 (Oppenheim's R ~ V^1/3)
    return {"M": M, "lam": lam, "R": R, "discrete": M / lam, "nonlocal": M ** 2 / (R * lam)}


LOWER = {"discrete": {"Oppenheim Eq.46 (1e-24 kg, 10/s)": 1e-24 / 10, "Janse Eq.4": 1e-25},
         "nonlocal": {"Oppenheim Eq.47 (1e-24 kg, 1 nm, 10/s)": (1e-24) ** 2 / (1e-9 * 10), "Janse Eq.5": 1e-35}}
pl = pedalino_lower()
LOWER["discrete"]["Pedalino 2026 inputs"] = pl["discrete"]
LOWER["nonlocal"]["Pedalino 2026 inputs"] = pl["nonlocal"]

say("=== A1/A2  Oppenheim CQ windows in the Janse figure of merit FOM_D2 = S_a N (m^2 s^-3) ===")
say(f"Pedalino-input lower bounds: M = {pl['M']:.3e} kg, lambda <= {pl['lam']:.1f} /s, R = {pl['R']*1e9:.2f} nm -> "
    f"discrete {pl['discrete']:.2e} kg s, non-local {pl['nonlocal']:.2e} kg^2 s/m")
FOMCLOSE = {}
for model in ("discrete", "nonlocal"):
    for lname, L in LOWER[model].items():
        vals = {cal: fr * L / up for cal, (up, fr) in UPPER[model].items()}
        FOMCLOSE[(model, lname)] = vals
        say(f"  {model:8s} lower={L:.2e} [{lname:38s}] FOM to close: Janse-cal {vals['J']:.2e}, Oppenheim-cal {vals['O']:.2e}")
say("  current FOMs (Janse Table I): " + "; ".join(f"{k} {v:.3g}" for k, v in FOM_TABLE.items()))


def nuclei(m, A):
    return m / (A * U)


MASSES = [("Rb cloud 1e6 atoms (Asenbaum-type)", 1e6 * 87 * U, 87), ("1 ug Au", 1e-9, 197), ("1 mg Au", 1e-6, 197),
          ("90 mg Au (Westphal source)", 9.0e-5, 197), ("2.55 kg Os sphere (Angeli Table I)", 2.55, 190.2),
          ("1.928 kg AuPt LPF test mass", 1.928, 196)]
say("\n  required one-sided acceleration ASD sqrt(FOM/N) (m s^-2 Hz^-1/2) for the most and least demanding thresholds:")
for model in ("discrete", "nonlocal"):
    vals = [v for (mm, _), d in FOMCLOSE.items() if mm == model for v in d.values()]
    lo, hi = min(vals), max(vals)
    for name, m, A in MASSES:
        N = nuclei(m, A)
        say(f"    {model:8s} {name:36s} N = {N:.2e}: ASD <= {np.sqrt(lo/N):.2e} ... {np.sqrt(hi/N):.2e}")
    row(branch="A", submodel=f"Oppenheim CQ, {'ultra-local discrete' if model=='discrete' else 'non-local continuous'}",
        observable="Janse FOM_D2 = S_a*N from an absolute acceleration-noise measurement",
        required=f"FOM_D2 <= {hi:.1e} (Janse-calibrated, Janse lower bound) down to {lo:.1e} m^2 s^-3 (other calibrations/lower bounds)",
        mass_timescale="any mass; required ASD = sqrt(FOM/N); white noise over the measurement band",
        current=f"best direct on Earth 0.298 (Gisler '22); Asenbaum '17 2.41e-11 (validity questioned by Janse)",
        model_dependence="D2(Phi) kernel choice; Janse Eq.5 lower bound not reproducible from Oppenheim Eq.47; "
                         "LPF/atom-interferometer points are relative measurements", value_lo=lo, value_hi=hi)


say("\n  FOM_D2 of planned targets (if run as absolute measurements):")
for lab, asd, m_, A_ in (("Angeli Table I thermal floor, 2.55 kg Os", None, 2.55, 190.2),
                         ("Fabiano 1e-18 m/s^2/rtHz, 1 mg Au", 1e-18, 1e-6, 197),
                         ("1e-18 m/s^2/rtHz, 90 mg Au", 1e-18, 9e-5, 197),
                         ("LPF 1.74e-15 (Janse value 1.78e-5 uses differential ASD)", 1.74e-15, 1.928, 196)):
    if asd is None:
        asd = np.sqrt(4 * KB * 0.01 * 2 * np.pi * 1e-4 / ((4 * np.pi / 3 * 2.26e4 * 0.03 ** 3) * 2e10))
    fom = asd ** 2 * nuclei(m_, A_)
    closes = [f"{mod}/{ln.split(' ')[0]}" for (mod, ln), d in FOMCLOSE.items() if fom <= min(d.values())]
    say(f"    {lab:58s} ASD {asd:.2e} -> FOM {fom:.2e}; closes (both calibrations): {', '.join(closes) if closes else 'none'}")

# closing from below with matter-wave coherence
say("\n  closing from below: matter-wave mass needed to lift the lower bound to today's (Janse) upper bound")
for tau in (0.01, 0.1, 1.0, 10.0, 100.0):
    m_disc = 1e-16 / tau                                    # M*tau >= 1e-16 kg s
    # non-local: M^2 tau / R >= 1e-24 with R = (M/rho)^(1/3), silica rho = 2200
    rho = 2200.0
    m_nl = (1e-24 / tau * rho ** (-1 / 3)) ** (3 / 5)
    say(f"    tau = {tau:6.2f} s: discrete M >= {m_disc:.2e} kg ({m_disc/U:.1e} u); non-local M >= {m_nl:.2e} kg ({m_nl/U:.1e} u)")
row(branch="A", submodel="Oppenheim CQ, both", observable="matter-wave coherence (raises the lower bound on D2)",
    required="discrete: M*tau >= 1e-16 kg s; non-local: M^2*tau/R >= 1e-24 kg^2 s/m (silica: M ~ 1.4e-16 kg at tau = 1 s)",
    mass_timescale="M ~ 1e-16 kg (~1e11 u) at tau ~ 1 s",
    current=f"Pedalino 2026: discrete {pl['discrete']:.1e} kg s, non-local {pl['nonlocal']:.1e} kg^2 s/m",
    model_dependence="lambda read as 1/tau-scale coherence ceiling; R ~ V^(1/3) as in Oppenheim et al.", value_lo=np.nan, value_hi=np.nan)

# ------------------------------------------------------------------ A3: Fabiano / Angeli non-entangling threshold
say("\n=== A3  non-entangling threshold, S_a(one-sided, per mass) < 4 G hbar / d^3 (Fabiano Eq. 26, converted) ===")
for d in (1e-4, 2e-4, 1e-3, 3e-3, 1e-2, 6e-2, 1e-1):
    S_fab = 4 * G * HBAR / d ** 3
    say(f"  d = {d*1e3:6.1f} mm: ASD < {np.sqrt(S_fab):.2e} m s^-2 Hz^-1/2   (Fabiano's own two-sided-sum form: sqrt(4 G hbar/d^3) = same number)")
S1mm = 4 * G * HBAR / 1e-9
say(f"  Fabiano quote check: 4 G hbar (1 mg)^2/(1 mm)^3 = {4*G*HBAR*(1e-6)**2/1e-9:.2e} N^2/Hz (paper: 2.8e-47); "
    f"LPF/threshold ASD ratio at 1 mm: {1.74e-15/np.sqrt(S1mm):.0f}")
# Angeli Table I
rhoOs, Rs, Om, T, Q, r = 2.26e4, 0.03, 2 * np.pi * 1e-4, 0.01, 2e10, 0.01
mA = 4 * np.pi / 3 * rhoOs * Rs ** 3
wG2 = G * rhoOs
GamG = np.pi * wG2 / (12 * Om)                     # beta = 1
S_ang = 4 * HBAR * Om * GamG / mA
S_th = 4 * KB * T * Om / (mA * Q)                  # one-sided thermal acceleration PSD, 4 k T gamma / m with gamma = Om/Q
Gam_th = KB * T / (HBAR * Q)
t_int = 1 / (r * GamG)
say(f"  Angeli Table I: m = {mA:.2f} kg, d = {2*Rs*100:.0f} cm, Gamma_G = {GamG:.2e} /s, gravity-noise ASD {np.sqrt(S_ang):.2e} "
    f"(2 G hbar/d^3 -> {np.sqrt(2*G*HBAR/(2*Rs)**3):.2e}); thermal ASD at Q = 2e10, 10 mK: {np.sqrt(S_th):.2e}; "
    f"Gamma_th = {Gam_th:.2e} /s; Gamma_G/Gamma_th = {GamG/Gam_th:.3f}; integration for r = 0.01: {t_int/86400:.1f} d (x25 for 5 sigma: {25*t_int/86400:.0f} d)")
QT_needed = KB / (HBAR * GamG)
say(f"  Q/T needed for Gamma_th = Gamma_G: {QT_needed:.1e} /K (Angeli: 2e14); with r = 0.01: {QT_needed*r:.1e} /K")
row(branch="A", submodel="any non-entangling classical gravity (CQ included only if assumed non-entangling)",
    observable="excess acceleration (force) noise of two gravitationally coupled masses",
    required="one-sided per-mass ASD < sqrt(4 G hbar/d^3): 5.3e-18 at d = 1 mm, 1.7e-19 at 1 cm, 3.9e-20 at 6 cm (m s^-2 Hz^-1/2)",
    mass_timescale="mass-independent; d = separation; Angeli geometry: 2.55 kg Os, 0.1 mHz, Q/T ~ 2e14 /K (2e12 /K with 1% thermal subtraction), ~2 d (x25 for 5 sigma)",
    current="LPF 1.74e-15 (space, single body, no nearby source); best ground torsion pendulums ~1e-13-1e-15 range (see survey)",
    model_dependence="factor-2 PSD conventions; white noise assumed; needs thermal-noise subtraction",
    value_lo=np.sqrt(4 * G * HBAR / 0.06 ** 3), value_hi=np.sqrt(S1mm))

# ------------------------------------------------------------------ A4: Fabiano CQ-specific minimum noise
say("\n=== A4  CQ-specific floor S_a >= 8 sqrt5 G hbar /(15 pi l^3) (Fabiano Eq. 45), one-sided = 2x ===")
for ell in (1e-4, 1e-3, 1e-2, 0.046):
    S = 2 * 8 * np.sqrt(5) * G * HBAR / (15 * np.pi * ell ** 3)
    say(f"  l = {ell*1e3:6.1f} mm: ASD floor {np.sqrt(S):.2e}; LPF (l = 46 mm) / floor = {1.74e-15/np.sqrt(S):.2e}")
row(branch="A", submodel="Layton-Oppenheim CQ form (Fabiano Eqs. 40-45), no entanglement assumption",
    observable="acceleration noise of a body of size l", required="ASD < sqrt(16 sqrt5 G hbar/(15 pi l^3)): " + ", ".join(f"{np.sqrt(16*np.sqrt(5)*G*HBAR/(15*np.pi*l_**3)):.1e} (l = {lab})" for l_, lab in ((1e-3, "1 mm"), (1e-2, "1 cm"), (0.046, "46 mm"))),
    mass_timescale="body size l = UV cutoff; mass-independent", current="LPF 1.74e-15 at l = 46 mm",
    model_dependence="cutoff l not fixed by theory (unrenormalised); O(1) factors", value_lo=np.nan, value_hi=np.nan)

# ------------------------------------------------------------------ A5: BMV toy parameters
m, dx, dmin, Tb = 1e-14, 250e-6, 200e-6, 2.5
pos1, pos2 = np.array([0.0, dx]), np.array([dx + dmin, 2 * dx + dmin])
Rm = np.abs(pos1[:, None] - pos2[None, :])
PHI = G * m ** 2 * Tb / (HBAR * Rm)
DPHI = PHI[1, 0] + PHI[0, 1] - PHI[0, 0] - PHI[1, 1]
say("\n=== A5  BMV toy (repo parameters) ===")
say(f"  entangling phase over 2.5 s: {DPHI:.3f} rad (rate {DPHI/Tb:.3f} rad/s); repo dephasing ceiling 0.03 /s -> gamma*t = 0.075")
for mm in (1e-15, 1e-14, 1e-13):
    say(f"  m = {mm:.0e} kg: entangling phase {DPHI*(mm/m)**2:.3g} rad")
row(branch="A", submodel="gravity-mediated entanglement (any classical/LOCC mediator)", observable="entanglement witness W > 1 (Chevalier-type) or negativity",
    required=f"W >= 1.12 at m = 1e-14 kg, dx = 250 um, 200 um closest approach, 2.5 s (phase {DPHI:.2f} rad); total dephasing < 0.03 /s per mass",
    mass_timescale="1e-14 kg, 2.5 s", current="no gravity-mediated entanglement experiment has run; largest superposed masses ~1e-22 kg (Pedalino 2026)",
    model_dependence="witness only certifies entanglement; a null needs dephasing budget below 0.03/s to be informative", value_lo=np.nan, value_hi=np.nan)

# ------------------------------------------------------------------ B1/B2: information noise, whole-body reading
ref = references()
say("\n=== B  information-dependent noise, whole-body reading ===")
for v in ("D1", "D2"):
    say(f"  {v}: today's ceiling {float(lambda_int(v, 1e-9)):.2e} (r_c << grating), {float(lambda_int(v, 1e-7)):.2e} (100 nm), "
        f"{float(lambda_int(v, 1e-6)):.2e} (1 um) /s per {'k_B' if v=='D1' else 'atom'}")
say(f"  reference rates per atom: grav. nuclear {ref['grav_hi']:.1e}, grav. atomic {ref['grav_lo']:.1e}, Hubble {ref['hubble']:.2e} /s")
c2 = float(lambda_int("D2", 1e-9))
for target, lab in ((c2 / 10, "10x"), (c2 / 100, "100x"), (ref["grav_hi"], "grav-nuclear")):
    say(f"  D2 target {lab:12s} Lambda = {target:.2e} /s: interferometer needs N*tau >= {-np.log(0.95)/target:.2e} atom s (5 % visibility, r_c << dx)")


def lam_force(S_a_asd, m, m_a_u, info_per_atom, rc):
    N = m / (m_a_u * U)
    return S_a_asd ** 2 * m ** 2 * rc ** 2 / (N * info_per_atom * HBAR ** 2)


def debye_S(T, thD):
    return (4 * np.pi ** 4 / 5) * (T / thD) ** 3


SENS = [("LISA Pathfinder (per TM; differential/sqrt2)", 1.74e-15 / np.sqrt(2), 1.928, 196, 5.5, "293 K"),
        ("LISA requirement-level (same TM, 3 fm/s^2/rtHz per TM)", 3e-15, 1.928, 196, 5.5, "293 K"),
        ("Fuchs '24 levitated magnet (Janse Table I)", 1.25e-9, 4e-7, 1081.1 / 17, debye_S(0.1, 300), "~mK, D1 ~0"),
        ("Angeli Table I mK pendulum (thermal-floor ASD)", np.sqrt(S_th), 2.55, 190.2, debye_S(0.01, 500), "10 mK, D1 ~0")]
say("\n  force-noise reach on the whole-body Lambda (per atom D2 / per k_B D1), r_c = 100 nm and 1 um:")
for name, asd, mm, ma, s_at, tlab in SENS:
    for rc in (1e-7, 1e-6):
        l2 = lam_force(asd, mm, ma, 1.0, rc); l1 = lam_force(asd, mm, ma, s_at, rc)
        say(f"    {name:52s} r_c = {rc*1e9:5.0f} nm: D2 {l2:.2e} (ceiling/this = {float(lambda_int('D2', rc))/l2:.2e}); "
            f"D1 {l1:.2e} ({tlab})")
# consistency with repo LPF number
i100 = int(np.argmin(abs(nc.RC - 1e-7)))
say(f"  repo check: LPF D2 limit at 100 nm from decision_space.references() = {ref['lisa']:.3g} /s; here "
    f"{lam_force(1.74e-15/np.sqrt(2), 1.928, 196, 1.0, 1e-7):.3g} /s")
row(branch="B", submodel="D2 whole-body (per bound atom)", observable="matter-wave decoherence of an isolated body",
    required=f"Lambda < {c2/10:.1e} (10x), {c2/100:.1e} (100x) /s per atom; N*tau >= {-np.log(0.95)/(c2/10):.0f}, {-np.log(0.95)/(c2/100):.0f} atom s; "
             f"gravity-strength reference {ref['grav_hi']:.1e} /s needs N*tau ~ {-np.log(0.95)/ref['grav_hi']:.1e} atom s",
    mass_timescale="e.g. 1e5 atoms x 0.2 s for 10x/100x, interference at grating period >~ r_c", current="2.73e-3 /s per atom (Pedalino 2026, r_c << 133 nm)",
    model_dependence="r_c: ceiling weakens as (2 r_c/dx)^2 for r_c > dx; body rule; no predicted rate", value_lo=c2 / 100, value_hi=c2 / 10)
row(branch="B", submodel="D2 whole-body (per bound atom)", observable="acceleration noise of a free or levitated body",
    required="Lambda_lim = S_a m^2 r_c^2/(N hbar^2) below the interferometric ceiling: at r_c = 100 nm needs S_a*m below LPF's by >~100x",
    mass_timescale="large isolated masses; any band where noise is white", current="LPF: ceiling/LPF = 0.009 at 100 nm (LPF weaker by ~110x)",
    model_dependence="torsion-pendulum bob on a fibre is not an isolated body under a binding-force body rule; r_c^2 scaling", value_lo=np.nan, value_hi=np.nan)

# ------------------------------------------------------------------ B3: per-atom with cutoff, calorimetry requirement
say("\n=== B3  local per-atom (D2) with cutoff, independent per atom (model B): heating to exclude the ceiling rate ===")
from decision_space import frac_B   # noqa: E402
for rc in (1e-8, 1e-7):
    lam = float(lambda_int("D2", rc))
    for ma, thD, lab in ((200.0, 105.0, "Pb/Au-like, theta_D 105 K"), (56.0, 470.0, "Fe, theta_D 470 K")):
        P_white = nc.heating_per_kg(lam, 1.0, ma, rc)
        fD = KB * thD / 6.62607015e-34
        for fc in (1e9, 1e10, 1e11):
            r_ = fc / fD
            fr_s = min(r_, 1.0) ** 3
            fr_l = 3 * r_ ** 2 * (1 - r_ * np.arctan(1 / r_))
            say(f"  r_c = {rc*1e9:4.0f} nm, {lab:26s} white {P_white:.2e} W/kg; f_c = {fc/1e9:5.0f} GHz: sharp {P_white*fr_s:.2e}, Lorentzian {P_white*fr_l:.2e} W/kg")
say("  (repo benchmarks: cryogenic 1e-11 W/kg (prereg B2); QUEST-DMC-derived 2.9e-11 W/kg, underground 4.5e-12 W/kg (6 Nov notes))")
row(branch="B", submodel="D2 local per-atom with high-frequency cutoff f_c (independent per atom)", observable="unexplained bulk heating (W/kg) at T where phonons below f_c dominate",
    required="see B3 lines: e.g. f_c = 10 GHz, r_c = 100 nm, Pb-like: Lorentzian ~1e-11 W/kg level", mass_timescale="bulk calorimetry, mK",
    current="1e-11 W/kg (Adler & Vinante 2018 as used in repo)", model_dependence="spatial correlation (r_c) and cutoff shape; ceilings need N^2 scaling if correlated",
    value_lo=np.nan, value_hi=np.nan)


# ------------------------------------------------------------------ S: projected reach of surveyed experiments
say("\n=== S  projected reach of surveyed experiments (inputs from retrieved sources; assumptions flagged) ===")
g0 = 9.80665
# MAGIS-100 (Abe et al. 2021, Fig. 3 caption): 1e-14 g/rtHz initial (1e6 atoms/s), 6e-17 g/rtHz upgraded (1e8 atoms/s);
# atoms per shot: ~1e6 (paper's mean-field estimate); upgraded N per shot ASSUMED 1e8 (flux x 1 s)
for lab, asd, N in (("MAGIS-100 initial spec", 1e-14 * g0, 1e6), ("MAGIS-100 upgraded spec", 6e-17 * g0, 1e8)):
    fom = asd ** 2 * N
    closes = [f"{mod}/{ln.split(' ')[0]}" for (mod, ln), d in FOMCLOSE.items() if fom <= min(d.values())]
    say(f"  {lab:26s} ASD {asd:.1e}, N {N:.0e}: FOM {fom:.1e} -> below thresholds: {', '.join(closes)}")
# mg-scale and levitated sensors vs the A3 threshold at their own separation scale
for lab, asd, d in (("Westphal '21 (Janse Table I)", 4.16e-9, 2.4e-3), ("Fuchs '24 levitated magnet", 1.25e-9, 1e-3),
                    ("Herbst '26 mK membrane (1.3 mg, kHz)", 6.1e-10, 1e-3), ("LPF per TM (no nearby source)", 1.74e-15 / np.sqrt(2), 1e-3)):
    thr = np.sqrt(4 * G * HBAR / d ** 3)
    say(f"  {lab:38s} ASD {asd:.2e}; A3 threshold at d = {d*1e3:.1f} mm: {thr:.2e}; gap {asd/thr:.1e}x in ASD")
# matter-wave: Pedalino outlook (MDa at ~25 m/s, same 2 x 0.983 m flight) and MAQRO-class space proposals
def mw(label, M_u, n_atoms, tau, delta, rho, info_D1_per_atom=None):
    M = M_u * U
    lam = -np.log(1 - delta) / tau
    R = (M / rho) ** (1 / 3)
    lowD, lowN = M / lam, M ** 2 / (R * lam)
    LamD2 = lam / n_atoms
    say(f"  {label:44s} M = {M:.2e} kg, tau = {tau:.3g} s: CQ lower bounds discrete {lowD:.1e} kg s (closes from below if > 1e-16), "
        f"non-local {lowN:.1e} (if > 1e-24); D2 whole-body Lambda <= {LamD2:.1e} /s per atom ({c2/LamD2:.0f}x below today's ceiling; "
        f"gravity-nuclear ref {ref['grav_hi']:.1e})")
    return dict(lowD=lowD, lowN=lowN, LamD2=LamD2)
SC = {}
SC["Na 1 MDa"] = mw("Na cluster 1 MDa at 25 m/s (22 % loss)", 1e6, 1e6 / 23, 2 * 0.983 / 25, 0.22, 970.0)
SC["Na 1 MDa 5%"] = mw("Na cluster 1 MDa at 25 m/s (5 % loss)", 1e6, 1e6 / 23, 2 * 0.983 / 25, 0.05, 970.0)
SC["MAQRO 1e9"] = mw("MAQRO-class silica 1e9 u, 100 s (5 % loss)", 1e9, 1e9 / 20, 100.0, 0.05, 2200.0)
SC["MAQRO 1e10"] = mw("MAQRO-class silica 1e10 u, 100 s (5 % loss)", 1e10, 1e10 / 20, 100.0, 0.05, 2200.0)
say("  (MAQRO-class numbers are illustrative: masses >~1e9 u and 10-100 s free evolution from the MAQRO-PF white paper;"
    " superposition size vs r_c not modelled; silica mean atomic mass 20 u)")

with open("watchlist_thresholds.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=list(ROWS[0].keys())); w.writeheader(); w.writerows(ROWS)
with open("watchlist_thresholds_output.txt", "w", encoding="utf-8") as f:
    f.write("\n".join(OUT) + "\n")
