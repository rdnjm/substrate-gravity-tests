"""Pion vacuum Cherenkov for a parton-composite lattice, and photopion loss lengths for equal coefficients (4 Dec 2026).

Follows maccione_check.py. Two questions:
 (1) A nearest-neighbour lattice gives every fundamental field E^2 = p^2 + eta p^4/M_Pl^2 with eta = -g^2/12 (a = g l_P).
     A hadron's coefficient is eta_h = S_h eta with S_h = sum over partons of int x^3 f(x) dx (Gagnon & Moore 2004,
     PRD 70 065002, Eq. 24 and Table II). Is eta_pi/eta_p = S_pi/S_p different from 1, and if so does pion vacuum
     Cherenkov (VC), p -> p + pi, which uhecr_longrange_bounds.py leaves out, change the lattice bound?
 (2) For exactly equal coefficients (eta_p = eta_pi = eta_e), how long is the photopion energy-loss length on the full
     CMB spectrum, i.e. how far is photopion production really suppressed?

Method for (1). Threshold: maccione_check.p_vc (derived denominator eta_p(y^2-3y+3) - eta_pi y^2; checked there against
exact kinematics). Propagation: uhecr_longrange_bounds.py unchanged (continuous losses, SOPHIA cross section, Bethe-Heitler,
CMB only, parton case with S_e = 1 as in its scan), plus VC as a hard ceiling: above p_VC the emission rate is taken
to be effectively infinite (Maccione et al. 2009 treat VC the same way), so a proton injected above p_VC, or reaching
it, does not survive at that energy. Variant 'trunc': such protons are removed. Variant 'pileup': they reappear at
(1 - y*) p_VC, y* = the pion momentum fraction at threshold (the proton keeps only that share). Criteria as in
uhecr_longrange_bounds.criteria (one-sided proton-excess counts, E_1/2 shift) plus a two-sided Poisson deviance of the
pure-proton spectrum in the Auger bins >= 10^19.75 eV (normalised to the 10^19.65 bin), compared with the LI model.
Usage: python parton_vc_check.py   (writes parton_vc_check_output.txt, parton_vc_scan.csv)
"""
import numpy as np
import pandas as pd
import uhecr_longrange_bounds as U
import maccione_check as M

# Gagnon & Moore 2004, Table II: 10^2 x int x^3 f(x) dx at 10^11 GeV (rows: constituent; columns p, pi)
GM_TABLE = {"gluon": (0.061, 0.126), "1st gen. quark": (0.427, 0.900), "2,3rd gen. quark": (0.037, 0.076),
            "lepton doublet": (0.001, 0.001), "lepton singlet": (0.000, 0.000), "U(1) gauge field": (0.007, 0.011),
            "SU(2) gauge field": (0.012, 0.025), "Higgs boson": (0.000, 0.001), "Total": (0.546, 1.14)}
S_P, S_PI = 0.546e-2, 1.14e-2


def eta_fund(g):
    return -(g ** 2) / 12.0


def p_vc_lattice(g, sp=S_P, spi=S_PI):
    """log10 pion-VC threshold momentum [eV] for the parton-composite lattice; inf if none."""
    e = eta_fund(g)
    return np.log10(M.p_vc(sp * e, spi * e, printed=False))


def y_star(g, sp=S_P, spi=S_PI):
    y = np.linspace(1e-4, 1 - 1e-4, 200000)
    e = eta_fund(g)
    num = 1 / (1 - y) + M.M_PI ** 2 / (M.M_P ** 2 * y ** 2)
    den = sp * e * (y ** 2 - 3 * y + 3) - spi * e * y ** 2
    ok = den > 0
    return float(y[ok][np.argmin(num[ok] / den[ok])])


def spectrum_vc(zs, lnE, dlog, le_vc, variant, ystar, **kw):
    """Observed spectrum with a VC ceiling at 10^le_vc eV (z-independent: the threshold is a momentum)."""
    J = U.spectrum(zs, lnE, dlog, **kw)
    if not np.isfinite(le_vc):
        return J
    # a proton observed at E_obs came from injection energy Eg(z); if Eg > p_VC it emitted at the source -> remove
    lnvc = le_vc * np.log(10)
    Eg = np.exp(lnE) / 1e18
    Q = Eg ** (-kw.get("gamma_g", 2.4)) * np.exp(-Eg / 10 ** (kw.get("lecut", 21.5) - 18))
    Q = np.where(lnE > np.log(10 ** U.LE_TAB[-1]), 0.0, Q)
    Q = np.where(lnE > lnvc, 0.0, Q)
    E0 = (10 ** U.LE_OBS) / 1e18
    m = kw.get("m", 0.0)
    w = (1 + zs[:, None]) ** m / ((1 + zs[:, None]) * U.hubble_ratio(zs)[:, None])
    J = np.trapezoid(w * Q * dlog * np.exp(lnE) / 1e18 / E0[None, :], zs, axis=0)
    J = np.where(U.LE_OBS >= le_vc, 0.0, J)
    if variant == "pileup":
        # protons that would have been injected above p_VC re-enter at (1 - y*) p_VC; add them as an injection line
        # (number per unit z = integral of Q above p_VC) propagated with the same trajectories: approximated by
        # re-weighting the injection spectrum in a 0.02-dex box just below the re-entry energy
        le_re = le_vc + np.log10(1 - ystar)
        Egv = 10 ** (le_vc - 18)
        gg = kw.get("gamma_g", 2.4); cut = 10 ** (kw.get("lecut", 21.5) - 18)
        xs = np.logspace(np.log10(Egv), np.log10(cut) + 1, 400)
        Nabove = np.trapezoid(xs ** (-gg) * np.exp(-xs / cut), xs)
        lo, hi = 10 ** (le_re - 0.02 - 18), 10 ** (le_re - 18)
        box = np.where((Eg >= lo) & (Eg <= hi), Nabove / (hi - lo), 0.0)
        J = J + np.trapezoid(w * box * dlog * np.exp(lnE) / 1e18 / E0[None, :], zs, axis=0)
    return J


def crit(J, J0):
    """uhecr_longrange_bounds.criteria, but defined when the model has no protons in the 10^19.65 reference bin:
    then there is no proton excess in any bin (TS = 0 for every proton fraction)."""
    E = 10 ** U.LE_OBS
    m = (U.LE_OBS >= U.REF_LE - 0.05 - 1e-9) & (U.LE_OBS <= U.REF_LE + 0.05 + 1e-9)
    if np.trapezoid(J[m] * E[m], np.log(E[m])) > 0:
        return U.criteria(J, J0)
    out = {"logEh": U.E_half(U.LE_OBS, J), "logEh0": U.E_half(U.LE_OBS, J0)}
    out["dlogEh"] = out["logEh"] - out["logEh0"]
    for fp in (1.0, 0.1, 0.01):
        out[f"TS_{fp}"], out[f"Nexc_{fp}"] = 0.0, 0.0
    return out


def deviance(J):
    """Two-sided Poisson deviance of a pure-proton spectrum vs Auger counts in bins >= 10^19.75 (ref bin 10^19.65)."""
    with np.errstate(invalid="ignore", divide="ignore"):
        mu = U.REF_N * U.bin_counts(J)
    if not np.all(np.isfinite(mu)):
        return np.inf                      # no protons in the reference bin: a pure-proton model has none above it
    n = U.LIK_N
    t = 2 * (mu - n + np.where(n > 0, n * np.log(np.where(n > 0, n, 1) / np.maximum(mu, 1e-300)), 0.0))
    return float(t.sum())


if __name__ == "__main__":
    L = []
    P = L.append
    P("parton_vc_check.py -- pion vacuum Cherenkov for a parton-composite lattice; photopion loss lengths")
    P("")
    P("[1] Pion/proton coefficient ratio, Gagnon & Moore 2004 Table II (int x^3 f, 10^11 GeV)")
    for k, (a, b) in GM_TABLE.items():
        P(f"  {k:18s} p {a:6.3f} %  pi {b:6.3f} %  ratio {'-' if a == 0 else f'{b / a:.2f}'}")
    strong = [k for k in ("gluon", "1st gen. quark", "2,3rd gen. quark")]
    rr = [GM_TABLE[k][1] / GM_TABLE[k][0] for k in strong]
    P(f"  strong-interaction rows alone: ratio {min(rr):.2f}-{max(rr):.2f}; so for ANY non-negative split of the")
    P(f"  coefficient between quarks and gluons, eta_pi/eta_p lies in [{min(rr):.2f}, {max(rr):.2f}] (rows with 0.1 % weight aside)")
    P(f"  -> a lattice sits at eta_pi = {S_PI / S_P:.2f} eta_p, far off the diagonal eta_pi = eta_p")
    P("")
    P("[2] Pion VC threshold for the parton-composite lattice, eta = -g^2/12, eta_p = S_p eta, eta_pi = S_pi eta")
    P("  log10 g   eta_p        log10 p_VC/eV   y* (pion share at threshold)")
    for lg in (-2.0, -1.89, -1.5, -1.0, -0.5, 0.0, 0.25, 0.5, 1.0):
        g = 10 ** lg
        P(f"  {lg:6.2f}   {S_P * eta_fund(g):.2e}   {p_vc_lattice(g):6.2f}          {y_star(g):.3f}")
    ex = M.exact_threshold(S_P * eta_fund(1.0), S_PI * eta_fund(1.0))
    P(f"  exact kinematics at g = 1 (bisection): {ex:.3f}  vs expanded {p_vc_lattice(1.0):.3f}")
    for r in (1.5, 2.05, 2.11, 2.5):
        P(f"  sensitivity, ratio {r}: log10 p_VC at g = 1 is {p_vc_lattice(1.0, S_P, r * S_P):.2f}")
    P("")

    # ---------------- propagation scan
    disp = U.Dispersion(0.0, 4.0, lattice=True)
    sp = U.Species(disp, "parton", {"p": S_P, "pi": S_PI, "e": 1.0})
    z0, l0, d0 = U.li_traj("sophia")
    J0 = {s: U.spectrum(z0, l0, d0, **kw) for s, kw in U.SOURCES.items()}
    dev0 = {s: deviance(J0[s]) for s in U.SOURCES}
    lgs = np.round(np.arange(-2.6, 1.001, 0.05), 3)
    rows = []
    for lg in lgs:
        g = 10 ** lg
        zs, lnE, dl = U.trajectories(U.loss_table(sp, g))
        levc, ys = p_vc_lattice(g), y_star(g)
        for variant in ("novc", "trunc", "pileup"):
            for s, kw in U.SOURCES.items():
                J = U.spectrum(zs, lnE, dl, **kw) if variant == "novc" else spectrum_vc(zs, lnE, dl, levc, variant, ys, **kw)
                c = crit(J, J0[s])
                rows.append(dict(log_g=lg, variant=variant, src=s, log_pvc=levc, logEh=c["logEh"], dlogEh=c["dlogEh"],
                                 TS_1=c["TS_1.0"], TS_01=c["TS_0.1"], TS_001=c["TS_0.01"], dev=deviance(J), dev_LI=dev0[s]))
    df = pd.DataFrame(rows)
    df.to_csv("parton_vc_scan.csv", index=False, float_format="%.4f")
    sigA = float(np.hypot(0.0102, np.log10(1 + U.AUGER_ESCALE)))
    P("[3] Propagation scan, parton-composite lattice (S_p, S_pi as above, S_e = 1 as in uhecr_longrange_bounds.py),")
    P("    log10 g from -2.6 to 1.0 in 0.05 steps; source 'main' (gamma 2.4, E_cut 10^21.5, m = 0); pure protons unless stated")
    P(f"    Criteria: excess TS >= 2.71 (fp = 1, 0.1, 0.01), |dlog E_1/2| >= 2 sigma = {2 * sigA:.3f} dex, deviance >= LI + 4")
    P(f"    LI pure-proton deviance in the Auger bins (main source): {dev0['main']:.1f} for {U.LIK_N.size} bins; LI log E_1/2 = "
      f"{U.E_half(U.LE_OBS, J0['main']):.3f}; Auger E_1/2 from Table VI: {U.auger_ehalf():.3f}")
    main = df[df.src == "main"]
    fmt = lambda d: "  >1e3" if not d < 1e3 else f"{d:6.1f}"
    P("  (dev > 1e3: the model predicts no protons in a bin where Auger has events; inf when even the 10^19.65 bin is empty)")
    P("  log g  pVC   | no VC: dEh   TS_1   TS_0.1 |  trunc: dEh   TS_1  TS_0.1  dev  | pileup: dEh  TS_1  dev")
    for lg in lgs[::2]:
        a = main[(main.log_g == lg) & (main.variant == "novc")].iloc[0]
        b = main[(main.log_g == lg) & (main.variant == "trunc")].iloc[0]
        c = main[(main.log_g == lg) & (main.variant == "pileup")].iloc[0]
        P(f"  {lg:5.2f} {b.log_pvc:5.2f} | {a.dlogEh:+6.2f} {a.TS_1:7.1f} {a.TS_01:7.1f} | {b.dlogEh:+6.2f} {b.TS_1:6.1f} "
          f"{b.TS_01:6.1f} {fmt(b.dev)} | {c.dlogEh:+6.2f} {c.TS_1:6.1f} {fmt(c.dev)}")
    P("")
    P("  Allowed log10 g ranges within [-2.6, 1.0] ('main' = main source; 'all' = all six source models allow it;")
    P("  'any' = at least one does):")

    def ranges(mask, lg):
        out, start = [], None
        for x, m in zip(lg, mask):
            if m and start is None:
                start = x
            if not m and start is not None:
                out.append((start, prev)); start = None
            prev = x
        if start is not None:
            out.append((start, prev))
        return ", ".join(f"[{a:.2f}, {b:.2f}]" for a, b in out) or "none"

    for variant in ("novc", "trunc", "pileup"):
        sub = df[df.variant == variant]
        for name, ok in (("pure p: TS_1 < 2.71 and |dEh| < 2 sigma and dev < LI + 4",
                          lambda r: (r.TS_1 < 2.71) & (r.dlogEh.abs() < 2 * sigA) & (r.dev < r.dev_LI + 4)),
                         ("pure p, repo criteria only (TS_1 < 2.71 and dEh < 2 sigma)",
                          lambda r: (r.TS_1 < 2.71) & (r.dlogEh < 2 * sigA)),
                         ("10 % p (TS_0.1 < 2.71)", lambda r: r.TS_01 < 2.71),
                         ("1 % p (TS_0.01 < 2.71)", lambda r: r.TS_001 < 2.71)):
            okm = ok(sub)
            allm = sub.assign(ok=okm).groupby("log_g").ok.all().reindex(lgs).values
            anym = sub.assign(ok=okm).groupby("log_g").ok.any().reindex(lgs).values
            mainm = sub[sub.src == "main"].assign(ok=okm[sub.src == "main"]).set_index("log_g").ok.reindex(lgs).values
            P(f"    {variant:6s} {name:58s}: main {ranges(mainm, lgs)};  all {ranges(allm, lgs)};  any {ranges(anym, lgs)}")
    P("")
    P("  Repo convention (main source; first log10 g where TS >= 2.71, as uhecr_longrange_bounds.crossing), and where the")
    P("  proton excess falls back below 2.71 at larger g (exclusion becomes a band, not a ceiling):")
    for variant in ("novc", "trunc"):
        sub = main[main.variant == variant].sort_values("log_g")
        for key, lab in (("TS_1", "pure p"), ("TS_01", "10 % p"), ("TS_001", "1 % p")):
            ts = sub[key].values; lg = sub.log_g.values
            first = U.crossing(lg, ts, 2.71)
            back = np.nan
            if np.isfinite(first):
                i = np.where(lg >= first)[0]
                j = [k for k in i if ts[k] < 2.71]
                if j:
                    back = float(np.interp(2.71, [ts[j[0]], ts[j[0] - 1]], [lg[j[0]], lg[j[0] - 1]]))
            dv = sub.dev.values
            if not np.isfinite(first):
                P(f"    {variant:6s} {lab:7s}: never excluded in [-2.6, 1.0]")
                continue
            P(f"    {variant:6s} {lab:7s}: excluded from log g = {first:6.2f}" +
              (f" to {back:6.2f}; allowed again above" if np.isfinite(back) else " to the end of the grid") +
              ("" if key != "TS_1" or not np.isfinite(back) else
               f" (but deviance there > LI + 4 at every point: {bool(np.all(dv[lg >= back] > sub.dev_LI.values[0] + 4))})"))
    P("")

    # ---------------- photopion loss lengths, equal coefficients
    P("[4] Photopion energy-loss length on the full CMB (Planck spectrum, T = 2.7255 K), SOPHIA cross section, K scheme")
    P("    Universal (exactly equal) coefficients, lattice dispersion, eta = -g^2/12 for p, N and pi; Hubble distance "
      f"{U.DH_MPC:.0f} Mpc")
    les = np.array([19.5, 19.75, 20.0, 20.25, 20.5, 21.0])
    P("    eta           " + "  ".join(f"10^{x:<5}" for x in les) + "   [Mpc]")
    lam0, _ = U.pion_rates(10 ** les * U.EV, U.T0)
    P("    0 (LI)        " + "  ".join(f"{1 / x:8.2e}" for x in lam0))
    uni = U.Species(disp, "universal")
    for eta in (-1e-8, -1e-7, -1e-6, -1e-5, -1e-4, -1e-3):
        lam, _ = U.pion_rates(10 ** les * U.EV, U.T0, uni, np.sqrt(12 * abs(eta)))
        P(f"    {eta:9.0e}     " + "  ".join(("   inf  " if x <= 0 else f"{1 / x:8.2e}") for x in lam))
    P("    Parton-composite lattice (eta_p = S_p eta, eta_pi = S_pi eta), same energies:")
    for lg in (-2.0, -1.0, 0.0):
        lam, _ = U.pion_rates(10 ** les * U.EV, U.T0, sp, 10 ** lg)
        P(f"    log10 g {lg:5.1f}  " + "  ".join(("   inf  " if x <= 0 else f"{1 / x:8.2e}") for x in lam))
    P("    ('inf': the rate underflows double precision; the Wien factor exp(-x) is cut at x = 700.)")
    open("parton_vc_check_output.txt", "w", encoding="utf8").write("\n".join(L) + "\n")
    print("\n".join(L))
