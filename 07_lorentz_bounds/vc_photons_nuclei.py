"""Can photons or nuclei close the range that pion emission reopens for the parton-composite lattice? (4 Dec 2026)

Follows parton_vc_check.py, which found that with 10 % protons the lattice is excluded only for 0.016-0.14 l_P,
because protons above p_VC = 10^19.67 (a/l_P)^-1/2 eV emit pions in vacuum. Order-of-magnitude checks:
 [1] Do the emitted pions still decay (pi0 -> gamma gamma, pi+ -> mu+ nu, mu -> e nu nu) with the modified kinematics?
     Exact collinear energy balance, 60 digits, coefficients S_i * eta (eta = -g^2/12): S_p, S_pi, S_gamma, S_e from
     Gagnon & Moore 2004 Table II; S_mu and S_nu are not in that table and are scanned over 0.3-1.
 [2] Photon attenuation: pair production gamma gamma_b -> e+ e- with the LIV threshold shift (collinear, minimised over
     the electron share x), on the CMB plus the EBL (Dominguez et al. 2011 via ebltable; Franceschini 2008 as a check).
     Cross section: Breit-Wheeler, evaluated at s - Delta (the repo's 'threshold' scheme). No radio background:
     reported only where the LIV threshold is far above radio energies.
 [3] Photon flux from the protons that pion emission removes, vs Auger's integral photon-fraction limits
     (SD 2004-2020, arXiv:2209.05926: 1.6 %, 1.2 %, 3.2 % above 10, 20, 40 EeV, 95 % CL, E^-2).
     One third of the emitted pions are pi0 (isospin: p -> n pi+ has twice the rate of p -> p pi0); the pion takes y*
     of the proton momentum; each pi0 gives two photons with energies uniform in [0, E_pi]. Charged pions are not
     counted (their photons come later, at lower energy, through electrons). Transmission: uniform sources to z = 3,
     main source model, attenuation length at z = 0 and the observed energy (order of magnitude).
     Proton normalisation: fraction fp of Auger's counts in the 10^19.65 bin (as in the scan) in the model WITHOUT pion
     emission, i.e. the protons the sources would deliver; and, as a second anchor, fp of the counts at 10^19.05.
 [4] Nuclei, superposition picture, binding ignored: a nucleus of mass A emits pions above A p_VC. Auger has 6 events
     in 10^20.1-20.2 eV (PRD 102 062005 Table VI), so some nucleus with A p_VC >~ 10^20.1 eV must exist.
Requires: numpy, pandas, mpmath, ebltable (pip install ebltable; EBL model tables ship with it).
Usage: python vc_photons_nuclei.py   (writes vc_photons_nuclei_output.txt, vc_photons_scan.csv)
"""
import numpy as np
import pandas as pd
import mpmath as mp
import uhecr_longrange_bounds as U
import parton_vc_check as V

mp.mp.dps = 60
M_PL = 1.22e28                                   # eV, as uhecr_longrange_bounds (EPL)
ME, MMU, MPI0, MPIC = 0.51099895e6, 105.6584e6, 134.9768e6, 139.5704e6   # eV
S = {"p": 0.546e-2, "pi": 1.14e-2, "gamma": 76.9e-2, "e": 71.6e-2}     # Gagnon & Moore Table II
F_LIM = {19.0: 0.016, np.log10(2e19): 0.012, np.log10(4e19): 0.032}     # Auger SD photon-fraction limits
FLUX_LIM = {19.0: 2.11e-3, np.log10(2e19): 3.12e-4, np.log10(4e19): 1.72e-4}   # km^-2 sr^-1 yr^-1
SIGMA_T = 6.6524587e-25                          # cm^2
MPC_CM = 3.0856776e24


def E(p, m, s, g):
    p = mp.mpf(p)
    return mp.sqrt(p ** 2 + mp.mpf(m) ** 2 - mp.mpf(s) * mp.mpf(g) ** 2 / 12 * p ** 4 / mp.mpf(M_PL) ** 2)


def decay_margin(p, parent, daughters, g, nx=400):
    """max over collinear splits of E_parent - sum E_daughters [eV]; > 0 means allowed. daughters: [(m, S)] (2 or 3)."""
    m0, s0 = parent
    best = -mp.inf
    E0 = E(p, m0, s0, g)
    xs = np.linspace(1e-3, 1 - 1e-3, nx)
    if len(daughters) == 2:
        (m1, s1), (m2, s2) = daughters
        for x in xs:
            best = max(best, E0 - E(x * p, m1, s1, g) - E((1 - x) * p, m2, s2, g))
    else:
        (m1, s1), (m2, s2), (m3, s3) = daughters
        for x in xs[::8]:
            for y in xs[::8]:
                if x + y < 1:
                    best = max(best, E0 - E(x * p, m1, s1, g) - E(y * p, m2, s2, g) - E((1 - x - y) * p, m3, s3, g))
    return best


def s_threshold(Eg, g, nx=4001):
    """LIV pair-production threshold in s = 4 E eps (head-on) [eV^2] for a photon of energy Eg [eV]."""
    x = np.linspace(1e-7, 0.5, nx)
    x = np.unique(np.concatenate([x, np.logspace(-9, np.log10(0.5), nx)]))
    A = Eg ** 4 / M_PL ** 2 * g ** 2 / 12
    B = S["gamma"] - S["e"] * (x ** 3 + (1 - x) ** 3)
    return float(np.min(ME ** 2 / (x * (1 - x)) + A * B))


def sigma_bw(s):
    s = np.asarray(s, float)
    out = np.zeros_like(s)
    m = s > 4 * ME ** 2
    b = np.sqrt(1 - 4 * ME ** 2 / s[m])
    out[m] = 3 * SIGMA_T / 16 * (1 - b ** 2) * ((3 - b ** 4) * np.log((1 + b) / (1 - b)) - 2 * b * (2 - b ** 2))
    return out


def photon_field(model="dominguez"):
    """(eps [eV], dn/dln eps [cm^-3]) for CMB + EBL at z = 0."""
    from ebltable.ebl_from_model import EBL
    lmu = np.logspace(-1, 3.2, 600)                       # 0.1 - 1600 micron
    nuInu = EBL.readmodel(model).ebl_array(0.0, lmu)[0]   # nW m^-2 sr^-1
    eps_ebl = 1.23984198 / lmu                            # eV
    n_ebl = 4 * np.pi / 2.99792458e8 * nuInu * 1e-9 / (eps_ebl * 1.602176634e-19) * 1e-6   # cm^-3 per ln eps
    kT = 8.617333e-5 * 2.7255
    eps_c = np.logspace(-6, -1.5, 400)
    hc = 1.23984198e-4                                    # eV cm
    n_cmb = 8 * np.pi * eps_c ** 3 / hc ** 3 / np.expm1(eps_c / kT)     # cm^-3 per ln eps
    eps = np.concatenate([eps_c, eps_ebl[::-1]])
    n = np.concatenate([n_cmb, n_ebl[::-1]])
    o = np.argsort(eps)
    return eps[o], n[o]


def att_length(Eg, g, field):
    """Pair-production attenuation length [Mpc] of a photon of energy Eg [eV]; isotropic background."""
    eps, n = field
    D = s_threshold(Eg, g) - 4 * ME ** 2 if g > 0 else 0.0
    mu = np.linspace(-1, 1, 801)
    s = 2 * Eg * eps[:, None] * (1 - mu[None, :]) - D
    inner = np.trapezoid((1 - mu[None, :]) / 2 * sigma_bw(s), mu, axis=1)
    rate = np.trapezoid(n * inner, np.log(eps))           # cm^-1
    return np.inf if rate <= 0 else 1 / rate / MPC_CM


def transmission(lam, zmax=3.0, gamma_g=2.4):
    """Flux-weighted surviving fraction for uniform sources to zmax (z = 0 attenuation length, order of magnitude)."""
    if not np.isfinite(lam):
        return 1.0
    z = np.linspace(0, zmax, 3001)
    Hr = U.hubble_ratio(z)
    Dc = np.concatenate([[0], np.cumsum(0.5 * (1 / Hr[1:] + 1 / Hr[:-1]) * np.diff(z))]) * U.DH_MPC
    w = (1 + z) ** (-(gamma_g - 1)) / ((1 + z) * Hr)
    return float(np.trapezoid(w * np.exp(-Dc / lam), z) / np.trapezoid(w, z))


def auger_counts_above(le):
    """Auger Table VI events above 10^le eV (bins of 0.1 dex; partial bin by log-linear share)."""
    lo = U.AUGER_LE - 0.05
    tot = 0.0
    for c, n, l in zip(U.AUGER_LE, U.AUGER_N, lo):
        if l >= le - 1e-9:
            tot += n
        elif l + 0.1 > le:
            tot += n * (l + 0.1 - le) / 0.1
    return tot


if __name__ == "__main__":
    L = []
    P = L.append
    P("vc_photons_nuclei.py -- photons and nuclei in the range reopened by pion emission (parton-composite lattice)")
    P("")
    # ---------------- [1] decays
    P("[1] Decay kinematics at the pion momentum y* p_VC (exact collinear energy balance; > 0 = allowed) [eV]")
    P("  log g   p_pi/eV     pi0->gg        pi+->mu nu (S_mu,S_nu = 0.3 / 1.0)     mu->e nu nu (S 0.3 / 1.0)")
    for lg in (-0.85, 0.0, 1.0, 2.0, 2.64):
        g = 10 ** lg
        ppi = 10 ** V.p_vc_lattice(g) * V.y_star(g)
        d0 = decay_margin(ppi, (MPI0, S["pi"]), [(0, S["gamma"]), (0, S["gamma"])], g)
        dc = [decay_margin(ppi, (MPIC, S["pi"]), [(MMU, sl), (0, sl)], g) for sl in (0.3, 1.0)]
        dm = [decay_margin(ppi, (MMU, sl), [(ME, S["e"]), (0, sl), (0, sl)], g) for sl in (0.3, 1.0)]
        P(f"  {lg:5.2f}  {ppi:9.2e}   {mp.nstr(d0, 3):>10}    {mp.nstr(dc[0], 3):>10} / {mp.nstr(dc[1], 3):<10}"
          f"          {mp.nstr(dm[0], 3):>10} / {mp.nstr(dm[1], 3):<10}")
    ppi = 10 ** V.p_vc_lattice(1.0) * V.y_star(1.0)
    P(f"  Lorentz-invariant decay lengths at {ppi:.1e} eV: pi0 {ppi / MPI0 * 25.3e-9 / 1e3:.1f} km, "
      f"pi+ {ppi / MPIC * 7.80 / 1e3:.2e} km, mu (at 1/2 that energy) {ppi / 2 / MMU * 658.6 / 3.086e16:.1e} pc;"
      " all far shorter than a Mpc, so even a strongly suppressed rate still decays them")
    P("")
    # ---------------- [2] photon attenuation
    fd, ff = photon_field("dominguez"), photon_field("franceschini")
    P("[2] Photon pair-production attenuation length [Mpc] on CMB + EBL (Dominguez 2011; Franceschini 2008 in brackets),")
    P("    and the LIV threshold background-photon energy eps_th = s_th / (4E) [eV]. No radio background included.")
    les = (19.0, 19.3, 19.6, 20.0)
    P("  log g  " + "".join(f"   E = 10^{x}: eps_th, lambda          " for x in les))
    for lg in (None, -0.85, -0.5, 0.0, 0.5, 1.0, 1.5, 2.0, 2.64):
        row = []
        for le in les:
            Eg = 10 ** le
            g = 0.0 if lg is None else 10 ** lg
            et = (s_threshold(Eg, g) if g else 4 * ME ** 2) / (4 * Eg)
            row.append(f"{et:8.1e}  {att_length(Eg, g, fd):8.2e} [{att_length(Eg, g, ff):8.2e}]")
        P(f"  {'LI' if lg is None else f'{lg:5.2f}':>5}  " + "   ".join(row))
    P("  (LI values lack the radio background, which dominates there; they only check the CMB/EBL machinery.)")
    P("")
    # ---------------- [3] photon flux
    disp = U.Dispersion(0.0, 4.0, lattice=True)
    sp = U.Species(disp, "parton", {"p": V.S_P, "pi": V.S_PI, "e": 1.0})
    Eo = 10 ** U.LE_OBS
    rows = []
    for lg in np.round(np.arange(-0.85, 2.701, 0.05), 3):
        g = 10 ** lg
        zs, lnE, dl = U.trajectories(U.loss_table(sp, g))
        levc, ys = V.p_vc_lattice(g), V.y_star(g)
        Jn = U.spectrum(zs, lnE, dl, **U.SOURCES["main"])
        Jt = V.spectrum_vc(zs, lnE, dl, levc, "trunc", ys, **U.SOURCES["main"])
        dN = (Jn - Jt) * Eo                                     # removed protons per ln E (arbitrary units)

        def bincount(J, c):
            m = (U.LE_OBS >= c - 0.05 - 1e-9) & (U.LE_OBS <= c + 0.05 + 1e-9)
            return np.trapezoid(J[m] * Eo[m], np.log(Eo[m]))
        norm = {"46EeV": U.REF_N / bincount(Jn, U.REF_LE), "10EeV": U.AUGER_N[U.AUGER_LE == 19.05][0] / bincount(Jn, 19.05)}
        for le_g in F_LIM:
            Egam = 10 ** le_g
            Epi = ys * Eo
            per = np.where(Epi > Egam, 2 * (1 - Egam / Epi), 0.0) / 3      # photons above Egam per removed proton
            Ng_per_fp = {k: float(np.trapezoid(dN * per, np.log(Eo)) * v) for k, v in norm.items()}
            lam = att_length(10 ** (le_g + 0.15), g, fd)                  # at a typical photon energy above threshold
            T = transmission(lam)
            Nall = auger_counts_above(le_g)
            for k in norm:
                for fp in (0.1, 0.01):
                    frac = fp * Ng_per_fp[k] * T / Nall
                    rows.append(dict(log_g=lg, log_pvc=levc, logE_gamma=round(le_g, 3), anchor=k, fp=fp, lam_Mpc=lam,
                                     transm=T, photons_per_Auger_exposure=fp * Ng_per_fp[k] * T, N_all=Nall,
                                     photon_fraction=frac, limit=F_LIM[le_g], ratio_to_limit=frac / F_LIM[le_g]))
    df = pd.DataFrame(rows)
    df.to_csv("vc_photons_scan.csv", index=False, float_format="%.4g")
    P("[3] Photon fraction from pi0 of the protons removed by pion emission, vs Auger SD limits (ratio > 1: excluded)")
    P("    anchor 46EeV: fp of Auger's 10^19.65 bin as protons in the no-emission model (the scan's convention);")
    P("    anchor 10EeV: fp of Auger's 10^19.05 bin. Transmission T uses lambda at 10^0.15 above the threshold energy.")
    P("  log g  pVC  | >10 EeV: lam[Mpc]  T     ratio(46EeV,10%) ratio(10EeV,10%) | >20 EeV ratio 46/10 | >40 EeV ratio 46/10")
    for lg in np.round(np.arange(-0.85, 2.701, 0.25), 2):
        s = df[np.isclose(df.log_g, lg) & np.isclose(df.fp, 0.1)]
        if s.empty:
            continue
        def r(le, a):
            return s[np.isclose(s.logE_gamma, round(le, 3)) & (s.anchor == a)].iloc[0]
        a10 = r(19.0, "46EeV")
        P(f"  {lg:5.2f} {a10.log_pvc:5.2f} | {a10.lam_Mpc:9.2e} {a10.transm:5.3f}  {a10.ratio_to_limit:9.2e}   "
          f"{r(19.0, '10EeV').ratio_to_limit:9.2e}       | {r(np.log10(2e19), '46EeV').ratio_to_limit:8.2e} / "
          f"{r(np.log10(2e19), '10EeV').ratio_to_limit:8.2e} | {r(np.log10(4e19), '46EeV').ratio_to_limit:8.2e} / "
          f"{r(np.log10(4e19), '10EeV').ratio_to_limit:8.2e}")
    P("")
    for fp in (0.1, 0.01):
        for a in ("46EeV", "10EeV"):
            s = df[np.isclose(df.fp, fp) & (df.anchor == a)]
            worst = s.groupby("log_g").ratio_to_limit.max()
            exc = worst[worst > 1].index.values
            P(f"  fp = {fp:<4} anchor {a}: excluded by photons (any of the three limits) for log g in "
              + (f"[{exc.min():.2f}, {exc.max():.2f}] ({exc.size} of {worst.size} grid points)" if exc.size else "none")
              + f"; largest ratio {worst.max():.2e} at log g = {worst.idxmax():.2f}")
    P("")
    # ---------------- [4] nuclei
    P("[4] Nuclei (superposition, binding ignored): threshold A p_VC. Auger has 6 events in 10^20.1-20.2 eV.")
    P("    Largest log10(a/l_P) at which nucleus A still reaches 10^20.1 eV (14 % energy scale -> +-0.11 in log g):")
    lg_grid = np.linspace(-1, 4, 50001)
    pvc_grid = np.array([V.p_vc_lattice(10 ** x) for x in lg_grid[::500]])
    slope = np.polyfit(lg_grid[::500], pvc_grid, 1)
    P(f"    (p_VC fit: log10 p_VC = {slope[1]:.3f} + {slope[0]:.4f} log10 g)")
    for name, A in (("He", 4), ("N", 14), ("Si", 28), ("Fe", 56)):
        lgmax = (20.1 - np.log10(A) - slope[1]) / slope[0]
        P(f"    {name:2s} (A = {A:2d}): a <~ 10^{lgmax:.2f} l_P;  at a = l_P its threshold is 10^{slope[1] + np.log10(A):.2f} eV")
    open("vc_photons_nuclei_output.txt", "w", encoding="utf8").write("\n".join(L) + "\n")
    print("\n".join(L))
