"""Analysis of the pre-registered Everpresent-Lambda runs (docs/preregistrations/prereg_everpresent_lambda_desi.md).
Reads h1_chi2.npz and h2_chi2.npz; writes everpresent_results.txt and everpresent_results.json."""
import os, sys, json
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
from scipy.optimize import minimize_scalar
import bao_likelihood as bl

rng = np.random.default_rng(20261204); NBOOT = 200
lc = minimize_scalar(lambda Om: bl.lcdm_chi2(Om)[0], bounds=(0.2, 0.4), method="bounded", options=dict(xatol=1e-6))
CHI2_LCDM = float(lc.fun)

def logmeanexp(x):                     # x = -chi2/2 over surviving seeds
    m = np.max(x); return m + np.log(np.mean(np.exp(x - m)))

def seed_stats(c2, conditional=True):
    ok = np.isfinite(c2)
    if ok.sum() == 0: return dict(n_surv=0, m2lnL=np.inf, ess=0.0)
    x = -0.5 * c2[ok]
    lnL = logmeanexp(x) if conditional else logmeanexp(x) + np.log(ok.mean())
    w = np.exp(x - x.max()); ess = w.sum() ** 2 / (w ** 2).sum()
    return dict(n_surv=int(ok.sum()), m2lnL=float(-2 * lnL), ess=float(ess))

def boot_m2lnL(c2, idx):
    c = c2[idx]; ok = np.isfinite(c)
    return -2 * logmeanexp(-0.5 * c[ok]) if ok.any() else np.inf

out = dict(chi2_lcdm=CHI2_LCDM, Om_lcdm=float(lc.x)); lines = [f"LCDM: chi2_min = {CHI2_LCDM:.3f} at Om = {lc.x:.4f} (13 points)"]

# ---------------- H1 ----------------
if os.path.exists(os.path.join(HERE, "h1_chi2.npz")):
    d = np.load(os.path.join(HERE, "h1_chi2.npz")); A, C2, OM = d["alpha"], d["chi2"].astype(float), d["Om"].astype(float)
    N = C2.shape[1]; rows = []
    lines.append(f"\nH1 (Model 1, zero mean), {N} seeds per alpha")
    lines.append(" alpha   n_surv  surv_frac  -2lnL_hat  Delta1   ESS    f(chi2<=LCDM)  f(chi2<=LCDM+4)  min chi2   Om(best seed)")
    for k, al in enumerate(A):
        st = seed_stats(C2[k]); stu = seed_stats(C2[k], conditional=False); ok = np.isfinite(C2[k])
        f0 = float(np.mean(C2[k][ok] <= CHI2_LCDM)) if ok.any() else np.nan
        f4 = float(np.mean(C2[k][ok] <= CHI2_LCDM + 4)) if ok.any() else np.nan
        j = int(np.nanargmin(C2[k])) if ok.any() else -1
        r = dict(alpha=float(al), n_surv=st["n_surv"], m2lnL=st["m2lnL"], m2lnL_uncond=stu["m2lnL"], Delta1=st["m2lnL"] - CHI2_LCDM,
                 ess=st["ess"], f0=f0, f4=f4, chi2_min=float(np.nanmin(C2[k])) if ok.any() else np.nan,
                 Om_best=float(OM[k][j]) if j >= 0 else np.nan, best_seed=int(d["seeds"][j]) if j >= 0 else -1)
        rows.append(r)
        lines.append(f" {al:.3f}  {r['n_surv']:7d}  {r['n_surv']/N:8.4f}  {r['m2lnL']:9.2f}  {r['Delta1']:7.2f}  {r['ess']:6.1f}  {f0:12.2e}  {f4:14.2e}  {r['chi2_min']:8.2f}   {r['Om_best']:.3f}")
    kbest = int(np.argmin([r["m2lnL"] for r in rows])); D1 = rows[kbest]["Delta1"]
    bs = [boot_m2lnL(C2[kbest], rng.integers(0, N, N)) - CHI2_LCDM for _ in range(NBOOT)]
    verdict = ("strongly disfavoured" if D1 >= 9 else "disfavoured" if D1 >= 4 else "not distinguished" if D1 > -4 else "preferred")
    mc_limited = rows[kbest]["ess"] < 10
    # pre-registered secondary: alpha = 0.0085 (interpolate -2lnL between 0.008 and 0.009)
    a8 = [r for r in rows if abs(r["alpha"] - 0.008) < 1e-9][0]; a9 = [r for r in rows if abs(r["alpha"] - 0.009) < 1e-9][0]
    D_sn = 0.5 * (a8["Delta1"] + a9["Delta1"])
    out["H1"] = dict(rows=rows, alpha_best=rows[kbest]["alpha"], Delta1=D1, Delta1_boot_16_84=[float(np.percentile(bs, 16)), float(np.percentile(bs, 84))],
                     verdict=verdict, mc_limited=bool(mc_limited), Delta1_at_alpha_0085=D_sn)
    lines.append(f"\nH1 RESULT: max over alpha at alpha = {rows[kbest]['alpha']:.3f}: Delta1 = {D1:.2f} "
                 f"(bootstrap 16-84%: {np.percentile(bs,16):.2f} to {np.percentile(bs,84):.2f}); ESS = {rows[kbest]['ess']:.1f}"
                 f"{' [MONTE CARLO-LIMITED]' if mc_limited else ''} -> {verdict}")
    lines.append(f"H1 at supernova-preferred alpha = 0.0085 (mean of 0.008/0.009 rows): Delta1 = {D_sn:.2f}")
    lines.append(f"H1 best single seed overall (descriptive; look-elsewhere): chi2 = {min(r['chi2_min'] for r in rows):.2f} vs LCDM {CHI2_LCDM:.2f}")

# ---------------- H2 ----------------
if os.path.exists(os.path.join(HERE, "h2_chi2.npz")):
    d = np.load(os.path.join(HERE, "h2_chi2.npz")); A, L3, C2, OM = d["alpha"], d["lbar3"], d["chi2"].astype(float), d["Om"].astype(float)
    N = C2.shape[2]
    # alpha = 0: analytic LCDM on the same Lbar grid (deterministic), Om = 1/(1 + r + Lbar/3) with r = Omega_r h^2/0.14
    r = 4.18e-5 / 0.14
    def lcdm_on_grid(l3):
        Om = 1 / (1 + r + l3); a = np.linspace(0.28, 1, 7201)
        H2 = (a ** -3 + r * a ** -4 + l3)[:, None]
        return float(bl.chi2_profiled(bl.templates(a, H2))[0][0]), Om
    m2_0 = np.array([lcdm_on_grid(l)[0] for l in L3])
    prof = [float(np.min(m2_0))]; prof_l3 = [float(L3[np.argmin(m2_0)])]; ess_at = [np.inf]; nsurv = [N]
    for k in range(len(A)):
        m2 = np.array([seed_stats(C2[k, j])["m2lnL"] for j in range(len(L3))]); jb = int(np.argmin(m2))
        prof.append(float(m2[jb])); prof_l3.append(float(L3[jb])); ess_at.append(seed_stats(C2[k, jb])["ess"]); nsurv.append(seed_stats(C2[k, jb])["n_surv"])
    alphas = np.concatenate([[0.0], A]); lam = np.array(prof) - prof[0]
    lines.append(f"\nH2 (constant mean + fluctuation), {N} seeds per (alpha, Lbar)")
    lines.append(" alpha    lambda(alpha)  Lbar/3_best  Om(alpha=0 eq.)  n_surv   ESS")
    for a_, l_, b_, n_, e_ in zip(alphas, lam, prof_l3, nsurv, ess_at):
        lines.append(f" {a_:.4f}  {l_:12.2f}  {b_:10.2f}  {1/(1+r+b_):14.3f}  {n_:7d}  {e_:6.1f}")
    kmin = int(np.argmin(lam)); a95 = None
    for k in range(kmin, len(alphas) - 1):
        if lam[k] < 3.84 <= lam[k + 1]:
            a95 = float(alphas[k] + (3.84 - lam[k]) * (alphas[k + 1] - alphas[k]) / (lam[k + 1] - lam[k])); break
    pref = lam[kmin] <= -4
    out["H2"] = dict(alpha=alphas.tolist(), lam=lam.tolist(), lbar3_best=prof_l3, ess=[float(e) for e in ess_at], n_surv=nsurv,
                     alpha_hat=float(alphas[kmin]), lam_min=float(lam[kmin]), alpha95=a95, prefers_fluctuations=bool(pref),
                     sn_amplitude_excluded=(a95 is not None and a95 < 0.0051))
    lines.append(f"\nH2 RESULT: min lambda = {lam[kmin]:.2f} at alpha = {alphas[kmin]:.4f}; "
                 + ("DESI PREFERS fluctuations" if pref else f"alpha_95 = {a95:.4f}" if a95 else "alpha_95 not reached on grid")
                 + (f"; supernova-preferred amplitude (>= 0.0051) {'EXCLUDED' if (a95 is not None and a95 < 0.0051) else 'not excluded'}" if not pref else ""))

open(os.path.join(HERE, "everpresent_results.txt"), "w").write("\n".join(lines) + "\n")
json.dump(out, open(os.path.join(HERE, "everpresent_results.json"), "w"), indent=1)
print("\n".join(lines))
