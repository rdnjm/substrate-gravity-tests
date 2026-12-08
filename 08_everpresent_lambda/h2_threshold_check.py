"""Post hoc check (added 3 Dec 2026; review finding 1 of the Lorentz/Lambda slice): the H2 upper limit on alpha at the
pre-registered threshold lambda = 3.84 and at the one-sided threshold 2.71.

The pre-registered rule (prereg_everpresent_lambda_desi.md) puts alpha_95 where the profile statistic lambda(alpha)
crosses 3.84 (two-sided chi2_1 95 % quantile), by linear interpolation on the alpha grid. For a one-sided upper limit
with the null (alpha = 0) on the boundary of the parameter space, the asymptotic (Chernoff) distribution of lambda is
1/2 chi2_0 + 1/2 chi2_1, whose 95 % point is the chi2_1 90 % quantile, 2.706. 3.84 then corresponds to about 97.5 %
one-sided. Neither value is calibrated for this non-regular, seed-averaged likelihood (lambda grows like alpha^1.3 near
0); a frequentist CL would need mock DESI realisations. The pre-registered 3.84 value remains the headline.

Reads everpresent_results.json (lambda profile) and h2_chi2.npz (seed bootstrap, 200 resamples, same scheme as the
H1 bootstrap in analyse_everpresent.py). Writes h2_threshold_check.txt. Nothing else is changed.
"""
import os, sys, json
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
from scipy.stats import chi2
import bao_likelihood as bl

T2S = float(chi2.ppf(0.95, 1)); T1S = float(chi2.ppf(0.90, 1))


def cross(alphas, lam, t):
    k0 = int(np.argmin(lam))
    for k in range(k0, len(alphas) - 1):
        if lam[k] < t <= lam[k + 1]:
            return float(alphas[k] + (t - lam[k]) * (alphas[k + 1] - alphas[k]) / (lam[k + 1] - lam[k]))
    return None


def lmexp(x):
    m = np.max(x); return m + np.log(np.mean(np.exp(x - m)))


if __name__ == "__main__":
    res = json.load(open(os.path.join(HERE, "everpresent_results.json")))
    a = np.array(res["H2"]["alpha"]); lam = np.array(res["H2"]["lam"])
    lines = [f"thresholds: two-sided chi2_1 95 % = {T2S:.4f} (pre-registered 3.84); one-sided boundary 95 % = {T1S:.4f}"]
    a384 = cross(a, lam, 3.84); a271 = cross(a, lam, T1S)
    lines.append(f"linear interpolation (pre-registered method): alpha(3.84) = {a384:.5f}; alpha({T1S:.2f}) = {a271:.5f}")
    m = (a > 0) & (a <= 0.002)
    c = np.linalg.lstsq(np.vstack([a[m], a[m] ** 2]).T, lam[m], rcond=None)[0]
    qa = lambda t: float((-c[0] + np.sqrt(c[0] ** 2 + 4 * c[1] * t)) / (2 * c[1]))
    lines.append(f"quadratic through origin (alpha <= 0.002): alpha(3.84) = {qa(3.84):.5f}; alpha({T1S:.2f}) = {qa(T1S):.5f}")
    k = np.polyfit(np.log(a[1:4]), np.log(lam[1:4]), 1)[0]
    lines.append(f"local power-law index of lambda(alpha) over alpha = 0.0005-0.002: {k:.2f} (2 for a regular likelihood)")
    # supernova lower edge
    lsn = float(np.interp(0.0051, a, lam))
    lines.append(f"lambda at the supernova 2-sigma lower edge alpha = 0.0051 (linear interpolation): {lsn:.1f}")
    # seed bootstrap
    d = np.load(os.path.join(HERE, "h2_chi2.npz")); A, L3, C2 = d["alpha"], d["lbar3"], d["chi2"].astype(float)
    N = C2.shape[2]; r = 4.18e-5 / 0.14
    def lcdm(l3):
        aa = np.linspace(0.28, 1, 7201); H2 = (aa ** -3 + r * aa ** -4 + l3)[:, None]
        return float(bl.chi2_profiled(bl.templates(aa, H2))[0][0])
    p0 = min(lcdm(l) for l in L3)
    rng = np.random.default_rng(20261203); bs = {3.84: [], T1S: []}
    for _ in range(200):
        idx = rng.integers(0, N, N); prof = [p0]
        for kk in range(len(A)):
            best = np.inf
            for j in range(len(L3)):
                cc = C2[kk, j, idx]; ok = np.isfinite(cc)
                if ok.any(): best = min(best, -2 * lmexp(-0.5 * cc[ok]))
            prof.append(best)
        lb = np.array(prof) - p0
        for t in bs: bs[t].append(cross(a, lb, t))
    for t, v in bs.items():
        v = np.array([x for x in v if x is not None])
        lines.append(f"seed bootstrap (200), alpha({t:.2f}): 16/50/84 % = {np.percentile(v,16):.5f} / {np.percentile(v,50):.5f} / {np.percentile(v,84):.5f}")
    open(os.path.join(os.environ.get("RESULTS_DIR", HERE), "h2_threshold_check.txt"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))
