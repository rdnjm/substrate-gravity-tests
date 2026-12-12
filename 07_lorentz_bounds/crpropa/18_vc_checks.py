"""18_vc_checks.py -- robustness checks of the N -> N gamma emission cascade of 15_vc_rate.py.

Checks (referee follow-up to item 2.1):
  1  rate table: total rate Gamma(E), mean free path and energy-loss length at a = l_P, near-threshold power law.
  A  sampling: photon fractions drawn by the cascade follow p(y|E) = (dGamma/dy)/Gamma (chi^2 against direct
     integration), and waiting distances are drawn from Gamma(E) (exponential with mean hbar c / Gamma).
  B  energy closure per cascade: E0 = E_nucleon,final + sum of ALL emitted photon energies.
  C  convergence in the number of emissions: fraction of cascades still above threshold after N steps.
  3  spatial consistency: cascade completion distance and the injection-weighted fraction of nucleons whose
     loss length is not << the minimum source distance (1 Mpc in kit_config.RANGES).
  D  emission-kernel shape: final nucleon energy for alternative form factors (point-like; dipole^4).

Scaling with grain size: at fixed P = E/E_th, Q and |t| are independent of a and Gamma ~ 1/E ~ a^{1/2}, so all
lengths scale as 10^{-0.5 log10(a/l_P)}.
Usage: python 18_vc_checks.py [--n 10000] [--nvar 3000] [--fits gpu_real_rate.csv] [--out results_vc]
"""
import argparse, importlib.util, json, os, sys, time
import numpy as np, pandas as pd
from scipy.integrate import quad

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
_s = importlib.util.spec_from_file_location("vc_rate", os.path.join(HERE, "15_vc_rate.py"))
VR = importlib.util.module_from_spec(_s); _s.loader.exec_module(VR)
import kit_config as C

MPC, HBARC = VR.MPC, VR.HBARC
LOG_ETH = np.log10(VR.PTH_LP)                         # log10 E_th(N -> N gamma) [eV] at a = l_P
P_PION = 10 ** (19.6735 - 19.0376)                    # pion threshold / photon threshold (liv_physics, a-independent)
P0_GRID = [1.001, 1.01, 1.1, 1.5, 2.0, 3.0, 4.3]
GD2_NOM = VR.GD2


def set_kernel(name):
    VR.GD2 = {"nominal": GD2_NOM, "pointlike": (lambda t: 1.0), "dipole4": (lambda t: GD2_NOM(t) ** 2)}[name]
    VR._exact_cdf.__defaults__[0].clear()


def rate_table():
    x = np.geomspace(1e-14, 399.0, 400); G = np.empty_like(x); Gy = np.empty_like(x)
    for i, xi in enumerate(x):
        G[i], Gy[i] = VR.rates(1 + xi)
    return pd.DataFrame(dict(x=x, P=1 + x, Gamma_eV=G, mfp_m=HBARC / G, loss_length_m=HBARC / Gy))


def sampling_test(P, n, rng, nb=40):
    c, ys = VR._exact_cdf(P); y = np.interp(rng.random(n), c, ys)
    lo, hi = VR.window(P); edges = np.linspace(lo, hi, nb + 1)
    G = quad(lambda v: VR.dGdy(v, P, P * VR.PTH_LP), lo, hi, limit=400, points=[VR.YSTAR] if lo < VR.YSTAR < hi else None)[0]
    pe = np.array([quad(lambda v: VR.dGdy(v, P, P * VR.PTH_LP), a, b, limit=200)[0] for a, b in zip(edges[:-1], edges[1:])]) / G
    obs = np.histogram(y, edges)[0]; ok = pe * n >= 5
    chi2 = float((((obs - n * pe) ** 2) / (n * pe))[ok].sum()); ndf = int(ok.sum() - 1)
    f = VR._dGdy_vec(ys, P); Gt = float(np.sum(0.5 * (f[1:] + f[:-1]) * np.diff(ys)))
    return dict(P=P, n=n, chi2=chi2, ndf=ndf, Gamma_quad_eV=G, Gamma_grid_eV=Gt, rel_diff=Gt / G - 1,
                mean_y_sample=float(y.mean()), mean_y_exact=quad(lambda v: v * VR.dGdy(v, P, P * VR.PTH_LP), lo, hi, limit=400)[0] / G)


def make_mfp(tab):
    lx, lm = np.log(tab.x.values), np.log(tab.mfp_m.values)
    def mfp(P):
        u = np.log(P - 1)
        if u < lx[0]:                                    # x^-1/2 extrapolation below the table
            return float(np.exp(lm[0] - 0.5 * (u - lx[0])))
        return float(np.exp(np.interp(u, lx, lm)))
    return mfp


def cascade(P0, n, rng, mfp, nmax_hist=40):
    """Stochastic cascade: waiting distance ~ Exp(mfp(P)) from Gamma(E); photon fraction ~ p(y|E)."""
    Pf, L, ne, clos, near = np.empty(n), np.empty(n), np.zeros(n, int), np.empty(n), []
    Ptraj = np.full((n, nmax_hist + 1), np.nan)
    for i in range(n):
        P, d, Esum = P0, 0.0, 0.0; Ptraj[i, 0] = P
        while P > 1:
            d += rng.exponential(mfp(P))
            c, ys = VR._exact_cdf(P); y = np.interp(rng.random(), c, ys)
            Esum += y * P; P *= 1 - y; ne[i] += 1
            if ne[i] <= nmax_hist: Ptraj[i, ne[i]] = P
            if P > 1: near.append(P - 1)
        Pf[i], L[i], clos[i] = P, d, abs(P0 - P - Esum) / P0
    return Pf, L, ne, clos, np.array(near), Ptraj


def injection_fractions(tab, gammas, logRs, las, crit=(1e-3, 1.0), d_min_mpc=1.0):
    """Fraction of above-threshold injected nucleons (number per ln E: E Q(E)) with l_loss / d_min > crit."""
    lx, ll = np.log(tab.x.values), np.log(tab.loss_length_m.values)
    A_loss = float(np.exp(ll[0] + 0.5 * lx[0]))                 # l_loss = A_loss x^{-1/2} near threshold
    rows = []
    for sp, (A, Z) in C.SPECIES.items():
        for la in las:
            s = 10 ** (-0.5 * la); Eth = 10 ** (LOG_ETH - 0.5 * la) * A
            lgE = np.linspace(np.log10(Eth), np.log10(Z) + C.LOG_EMAX_PER_Z, 6000); E = 10 ** lgE; x = E / Eth - 1
            x[0] = 1e-300
            lloss = np.where(x < tab.x.values[0], A_loss * x ** -0.5, np.exp(np.interp(np.log(np.maximum(x, 1e-300)), lx, ll))) * s
            r = lloss / (d_min_mpc * MPC)
            for g in gammas:
                for lR in logRs:
                    w = E ** (1 - g) * np.exp(-E / (Z * 10 ** lR)); W = np.trapezoid(w, lgE)
                    if W <= 0: continue
                    row = dict(species=sp, log_a=la, gamma=g, logR=lR)
                    for cr in crit:
                        hi = (r > cr) & (x > 1)
                        f_hi = np.trapezoid(np.where(hi, w, 0), lgE) / W
                        x_lo = (A_loss * s / (cr * d_min_mpc * MPC)) ** 2           # low end: x < x_lo has r > cr
                        dens0 = w[1] / (W * np.log(10) * 1.0)                        # dN/dx at threshold (per unit x)
                        row[f"frac_r>{cr:g}"] = f_hi + dens0 * x_lo
                    rows.append(row)
    return pd.DataFrame(rows), A_loss


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results_vc"); ap.add_argument("--n", type=int, default=10000)
    ap.add_argument("--nvar", type=int, default=3000); ap.add_argument("--fits", default=None)
    ap.add_argument("--seed", type=int, default=20261210)
    a = ap.parse_args(); os.makedirs(a.out, exist_ok=True); rng = np.random.default_rng(a.seed); t0 = time.time()
    summ = {}

    tab = rate_table(); tab.to_csv(os.path.join(a.out, "vc_checks_rate_table.csv"), index=False)
    m = tab.x < 1e-6; sl = np.polyfit(np.log(tab.x[m]), np.log(tab.mfp_m[m]), 1)
    summ["near_threshold_mfp_slope"] = float(sl[0]); summ["mfp_amplitude_m"] = float(np.exp(sl[1]))
    print(f"[1] rate table {time.time() - t0:.0f}s  mfp ~ x^{sl[0]:.4f}")

    S = pd.DataFrame([sampling_test(P, 200000, rng) for P in (1.01, 1.5, 3.0, 4.3)])
    S.to_csv(os.path.join(a.out, "vc_checks_sampling.csv"), index=False); print("[A] sampling\n", S.round(5).to_string())

    mfp = make_mfp(tab); rows, nrows, nears = [], [], []
    for P0 in P0_GRID:
        Pf, L, ne, clos, near, Ptraj = cascade(P0, a.n, rng, mfp)
        nears.append(near)
        rows.append(dict(P0=P0, n=a.n, Pf_mean=Pf.mean(), Pf_p16=np.quantile(Pf, .16), Pf_p84=np.quantile(Pf, .84),
                         n_emit_mean=ne.mean(), n_emit_max=int(ne.max()), closure_max=float(clos.max()),
                         L_median_m=np.median(L), L_p99_m=np.quantile(L, .99), L_p999_m=np.quantile(L, .999), L_max_m=L.max()))
        for N in range(1, 41):                       # C: truncation after N emissions
            unf = ne > N; Ptr = np.where(unf, Ptraj[:, min(N, 40)], Pf)
            nrows.append(dict(P0=P0, N=N, frac_unfinished=unf.mean(), mean_Pf_trunc=Ptr.mean(), mean_Pf_full=Pf.mean()))
        print(f"[B,C,3] P0={P0}: {time.time() - t0:.0f}s")
    CA = pd.DataFrame(rows); CA.to_csv(os.path.join(a.out, "vc_checks_cascade.csv"), index=False)
    pd.DataFrame(nrows).to_csv(os.path.join(a.out, "vc_checks_nemit.csv"), index=False)
    print(CA.round(4).to_string())
    near = np.concatenate(nears); ntot = a.n * len(P0_GRID)
    dens = {f"{e:g}": float((near < e).sum() / (ntot * e)) for e in (1e-1, 1e-2, 1e-3)}
    summ["intermediate_density_near_threshold_per_cascade_per_unit_x"] = dens
    cdens = dens["0.01"]; Am = summ["mfp_amplitude_m"]
    for la in (-1.5, -0.3, 0.5):
        A_ = Am * 10 ** (-0.5 * la)
        summ[f"tail_frac_single_wait_gt_1kpc_la{la}"] = 2 * cdens * A_ ** 2 / (MPC / 1e3) ** 2
        summ[f"tail_frac_single_wait_gt_1Mpc_la{la}"] = 2 * cdens * A_ ** 2 / MPC ** 2

    las = [-1.5, -1.0, -0.5, -0.3, 0.0, 0.5]
    INJ, A_loss = injection_fractions(tab, gammas=[-1.5, -1.0, -0.5, 0.0, 0.5, 1.0, 1.5, 2.0, 2.5],
                                      logRs=[18.0, 18.5, 19.0, 19.5, 20.0, 20.4], las=las)
    INJ.to_csv(os.path.join(a.out, "vc_checks_injection.csv"), index=False); summ["loss_amplitude_m"] = A_loss
    summ["inj_worst_frac_r>0.001"] = float(INJ["frac_r>0.001"].max()); summ["inj_worst_frac_r>1"] = float(INJ["frac_r>1"].max())
    P_hi = {}
    for crit in (1e-3, 1.0):
        for la in las:
            r = tab.loss_length_m.values * 10 ** (-0.5 * la) / MPC; above = (r > crit) & (tab.x.values > 1)
            P_hi[f"crit{crit:g}_la{la}"] = float(tab.P.values[above].min()) if above.any() else None
    summ["P_where_loss_length_exceeds_crit_x_1Mpc"] = P_hi
    if a.fits:                                       # injection fractions for the combinations that shape the profile
        Fm = pd.read_csv(a.fits); best = Fm.groupby("k").D_gpu.transform("min"); rel = Fm[(Fm.D_gpu - best) < 3.84]
        summ["relevant_combos"] = int(len(rel))
        summ["relevant_gamma_range"] = [float(rel.gamma.min()), float(rel.gamma.max())]
        summ["relevant_logR_range"] = [float(rel.logR.min()), float(rel.logR.max())]
    print(f"[3] injection {time.time() - t0:.0f}s")

    krows = []
    for name in ("nominal", "pointlike", "dipole4"):
        set_kernel(name)
        tk = pd.DataFrame([dict(zip(("G", "Gy"), VR.rates(P))) | dict(P=P) for P in (1.01, 1.5, 3.0, 4.3)])
        for P0 in P0_GRID:
            Pf, L, ne, clos, _, _ = cascade(P0, a.nvar, rng, make_mfp(tab))
            krows.append(dict(kernel=name, P0=P0, n=a.nvar, Pf_mean=Pf.mean(), Pf_p16=np.quantile(Pf, .16), Pf_p84=np.quantile(Pf, .84),
                              n_emit_mean=ne.mean(), closure_max=float(clos.max()),
                              mfp_ratio_to_nominal_at_P0=float(np.nan)))
        for P in (1.01, 1.5, 3.0, 4.3):
            krows.append(dict(kernel=name, P0=P, n=0, Gamma_eV=float(tk.set_index("P").G[P])))
        print(f"[D] {name} {time.time() - t0:.0f}s")
    set_kernel("nominal")
    K = pd.DataFrame(krows); K.to_csv(os.path.join(a.out, "vc_checks_kernel.csv"), index=False)
    json.dump(summ, open(os.path.join(a.out, "vc_checks_summary.json"), "w"), indent=1)
    print(json.dumps(summ, indent=1)); print(f"done {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
