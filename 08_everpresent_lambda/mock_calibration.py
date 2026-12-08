"""Mock calibration of the H2 upper limit (pre-registration: docs/preregistrations/prereg_everpresent_mock_calibration.md,
written before any mock was generated). Added 4 Dec 2026.

Statistic as in run_everpresent.py / analyse_everpresent.py: lambda(alpha) = -2 ln[L_p(alpha)/L_p(0)], L_p the maximum
over the 41 Lbar grid values of the mean over surviving seeds (1-10,000) of exp(-chi2/2), r_d profiled; L_p(0) the
LCDM profile. Mocks: a surviving universe from independent seeds 20,001-30,000 at (alpha_t, Lbar*), scaled by its
best-fit r_d factor against the data, plus DESI-covariance Gaussian noise. 1,000 mocks per alpha_t.
Writes mock_calibration_results.json, mock_calibration_lambda.csv and mock_calibration_output.txt to the current dir.
Usage: python mock_calibration.py [n_mocks]
"""
import os, sys, json, time
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
import everpresent_model1 as em, bao_likelihood as bl

A_T = np.array([0.0005, 0.001, 0.002, 0.003, 0.004])
L3 = np.round(np.arange(1.50, 3.5001, 0.05), 2)
SEEDS = np.arange(1, 10001); TRUTH_SEEDS = np.arange(20001, 30001); BATCH = 1000
COMMITTED = {0.0005: 0.8, 0.001: 1.9, 0.002: 4.5, 0.003: 6.7, 0.004: 8.4}     # README / everpresent_results.json
COV = np.loadtxt(os.path.join(HERE, "desi_gaussian_bao_ALL_GCcomb_cov.txt"))
CHOL = np.linalg.cholesky(COV)


def lmexp(x):
    m = np.max(x); return m + np.log(np.mean(np.exp(x - m)))


def build_templates(alpha):
    """T (13 x nl*ns, Lbar-major as in run_everpresent.h2_batch) and alive mask for template seeds."""
    Ts, As = [], []
    nl = len(L3)
    for i in range(0, len(SEEDS), BATCH):
        s = SEEDS[i:i + BATCH]; ns = len(s)
        xi = em.xi_for_seeds(s)
        o = em.simulate_bao(xi, alpha, lbar=3 * np.repeat(L3, ns), cols=np.tile(np.arange(ns), nl))
        Ts.append(em.templates_from_bao(o).reshape(13, nl, ns)); As.append(o["alive"].reshape(nl, ns))
    return np.concatenate(Ts, axis=2), np.concatenate(As, axis=1)      # (13, nl, N), (nl, N)


class Grid:
    """precomputed pieces for fast chi2 of any data vector against a template set."""
    def __init__(self, T, alive):
        self.alive = alive
        self.CT = np.einsum("ij,jkl->ikl", bl.CINV, T)
        self.tCt = np.einsum("ikl,ikl->kl", T, self.CT)

    def m2lnLp(self, d):
        dCd = d @ bl.CINV @ d
        tCd = np.einsum("i,ikl->kl", d, self.CT)
        c2 = dCd - tCd ** 2 / self.tCt
        best = np.inf
        for j in range(c2.shape[0]):
            ok = self.alive[j]
            if ok.any():
                best = min(best, -2 * lmexp(-0.5 * c2[j, ok]))
        return best


def lcdm_templates():
    r = 4.18e-5 / 0.14; aa = np.linspace(0.28, 1, 7201)
    # as in h2_threshold_check.lcdm: H^2 = a^-3 + r a^-4 + Lbar3 (the simulator takes lbar = 3 * Lbar3)
    return np.stack([bl.templates(aa, (aa ** -3 + r * aa ** -4 + l)[:, None])[:, 0] for l in L3], axis=1)   # 13 x nl


def m2lnLp0(d, T0):
    dCd = d @ bl.CINV @ d; CT0 = bl.CINV @ T0
    return float(np.min(dCd - (d @ CT0) ** 2 / np.sum(T0 * CT0, axis=0)))


if __name__ == "__main__":
    n_mocks = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
    t0 = time.time(); rng = np.random.default_rng(20261204)
    T0 = lcdm_templates()
    D = bl.D
    out = dict(alpha=A_T.tolist(), n_mocks=n_mocks, lam_data=[], lbar_star=[], t95=[], t95_boot16=[], t95_boot84=[],
               excl_271=[], excl_384=[], n_truth_alive=[])
    lam_rows = []
    p0_data = m2lnLp0(D, T0)
    for a in A_T:
        T, alive = build_templates(a)
        g = Grid(T, alive)
        # real data
        lam_data = g.m2lnLp(D) - p0_data
        # Lbar* on the data
        dCd = D @ bl.CINV @ D; c2 = dCd - np.einsum("i,ikl->kl", D, g.CT) ** 2 / g.tCt
        lnL = [lmexp(-0.5 * c2[j, alive[j]]) if alive[j].any() else -np.inf for j in range(len(L3))]
        ls = float(L3[int(np.argmax(lnL))])
        # truth universes at (a, Lbar*) from independent seeds
        xi = em.xi_for_seeds(TRUTH_SEEDS)
        o = em.simulate_bao(xi, a, lbar=np.full(len(TRUTH_SEEDS), 3 * ls), cols=np.arange(len(TRUTH_SEEDS)))
        Tt = em.templates_from_bao(o)[:, o["alive"]]
        _, Bt = bl.chi2_profiled(Tt)
        lam_m = np.empty(n_mocks)
        for m in range(n_mocks):
            k = rng.integers(Tt.shape[1])
            d = Bt[k] * Tt[:, k] + CHOL @ rng.standard_normal(13)
            lam_m[m] = g.m2lnLp(d) - m2lnLp0(d, T0)
        t95 = float(np.percentile(lam_m, 95))
        bs = [np.percentile(rng.choice(lam_m, n_mocks), 95) for _ in range(500)]
        out["lam_data"].append(float(lam_data)); out["lbar_star"].append(ls); out["t95"].append(t95)
        out["t95_boot16"].append(float(np.percentile(bs, 16))); out["t95_boot84"].append(float(np.percentile(bs, 84)))
        out["excl_271"].append(float(np.mean(lam_m > 2.706))); out["excl_384"].append(float(np.mean(lam_m > 3.841)))
        out["n_truth_alive"].append(int(Tt.shape[1]))
        lam_rows += [(a, m, v) for m, v in enumerate(lam_m)]
        print(f"alpha_t = {a}: lambda_data = {lam_data:.2f} (committed {COMMITTED[a]}), Lbar* = {ls}, "
              f"t95 = {t95:.2f} [{out['t95_boot16'][-1]:.2f}, {out['t95_boot84'][-1]:.2f}], "
              f"false exclusion at 2.71: {out['excl_271'][-1]:.3f}, at 3.84: {out['excl_384'][-1]:.3f}  "
              f"({time.time() - t0:.0f}s)", flush=True)
        del T, g
    # calibrated alpha_95
    diff = np.array(out["lam_data"]) - np.array(out["t95"])
    cal = None
    if diff[0] >= 0:
        cal = "below 0.0005"
    else:
        for k in range(len(A_T) - 1):
            if diff[k] < 0 <= diff[k + 1]:
                cal = float(A_T[k] + (0 - diff[k]) * (A_T[k + 1] - A_T[k]) / (diff[k + 1] - diff[k])); break
    out["alpha95_calibrated"] = cal if cal is not None else "no calibrated limit below 0.004"
    # same with the bootstrap band of t95
    for key, tk in (("alpha95_cal_t95lo", "t95_boot16"), ("alpha95_cal_t95hi", "t95_boot84")):
        dd = np.array(out["lam_data"]) - np.array(out[tk]); v = None
        for k in range(len(A_T) - 1):
            if dd[k] < 0 <= dd[k + 1]:
                v = float(A_T[k] + (0 - dd[k]) * (A_T[k + 1] - A_T[k]) / (dd[k + 1] - dd[k])); break
        out[key] = v
    json.dump(out, open("mock_calibration_results.json", "w"), indent=1)
    with open("mock_calibration_lambda.csv", "w") as f:
        f.write("alpha_t,mock,lambda\n"); f.writelines(f"{a},{m},{v:.6f}\n" for a, m, v in lam_rows)
    lines = [f"calibrated alpha_95 = {out['alpha95_calibrated']} (t95 bootstrap 16-84 %: {out['alpha95_cal_t95hi']} - "
             f"{out['alpha95_cal_t95lo']}); asymptotic: 1.74e-3 (3.84), 1.31e-3 (2.71)",
             f"supernova-preferred alpha >= 5.1e-3 excluded: {isinstance(cal, float) and cal < 5.1e-3}"]
    print("\n".join(lines))
