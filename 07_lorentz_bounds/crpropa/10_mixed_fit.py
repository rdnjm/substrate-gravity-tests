"""Mixed-composition fit of the Auger spectrum and Xmax moments with and without the lattice term; profile likelihood
in the grain size.

    python 10_mixed_fit.py --export mixed_export_asym.npz --out mixed_fit [--hadronic EPOS-LHC] [--lo 18.7]
                           [--no-sigma] [--xshift 0] [--escale all|1] [--procs 14]

Data: spectrum, PRD 102 062005 Table VI (Ncorr, Poisson deviance) in bins with centre >= lo + 0.05; Xmax moments,
PRD 90 122005 Table IV (Gaussian, statistical errors) in bins with lower edge >= lo (last bin [19.5, inf) taken to
10^20.8 eV). Optional coherent shift of the data <Xmax> by xshift x its systematic uncertainty.
Model: counts mu = sum_A n_A B_A (B = arrival spectrum of injected species A for source model (gamma, R) at grain size
a); arrival lnA moments from the same species sums; <Xmax>, sigma(Xmax) from the moments with the parametrisation
data/xmax_lnA_parametrisation.csv (evaluated at the true energy E_data / s). Free: n_A >= 0 (five species); profiled:
(gamma, R) on the export grid and the energy scale s in {1/1.14, 1, 1.14}. Photon constraint: integral photon flux
above 10/20/40 EeV (counts / exposure 60 400 km^2 sr yr) must not exceed the Auger alpha = 2 limits; imposed as a
steep penalty 1e4 sum max(0, ln(F/F_lim))^2 so the optimiser finds the constrained minimum.
Output: fits.csv (every grain size x source model x energy scale), profile.csv (minimum over source models and
energy scale per grain size), best.npz (best-fit predictions for the LI minimum and selected grain sizes).
"""
import argparse, os, sys, time
import subprocess
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
from scipy.optimize import minimize, nnls
import kit_config as C
import analysis as AN

HERE = os.path.dirname(os.path.abspath(__file__))
EXPOSURE = 60400.0                                     # km^2 sr yr, PRD 102 062005
PEN = 1e4


def load_data(lo):
    aug = AN.auger_spectrum()
    cen, N = np.asarray(aug["log10E"], float), np.asarray(aug["Ncorr"], float)
    sj = cen >= lo + 0.05 - 1e-9
    xm = pd.read_csv(os.path.join(HERE, "data", "auger_xmax_moments_1409.4809.csv"), comment="#")
    xm = xm[xm.lgE_lo >= lo - 1e-9].reset_index(drop=True)
    xm["hi"] = np.where(np.isfinite(xm.lgE_hi), xm.lgE_hi, 20.8)
    lim = AN.photon_limits()
    return dict(cJ=cen[sj], NJ=N[sj], xm=xm, lim=lim)


def par(model):
    p = pd.read_csv(os.path.join(HERE, "data", "xmax_lnA_parametrisation.csv"), comment="#").set_index("model")
    return p.loc[model]


class Fitter:
    def __init__(self, X, data, pr, use_sigma=True, xshift=0.0):
        self.X, self.d, self.pr, self.use_sigma = X, data, pr, use_sigma
        self.i0 = int(round((float(X["edges"][0]) - AN.LE_LO) / AN.DLE))
        self.nb = X["H"].shape[-1]
        xm = data["xm"]
        sys_ = np.where(xshift >= 0, xm.Xmax_sys_up, xm.Xmax_sys_lo)
        self.Xobs = xm.Xmax.values + xshift * sys_
        self.eX, self.Sobs, self.eS = xm.Xmax_stat.values, xm.sigma.values, xm.sigma_stat.values
        self.lim = {int(r["E0_EeV"]): r["alpha2"] * 1e-3 for r in data["lim"]}

    def pad(self, h):
        f = np.zeros(h.shape[:-1] + (AN.NB,)); f[..., self.i0:self.i0 + self.nb] = h; return f

    def binned(self, ia, s):
        """B (nmod, nsp, nJ), C0/C1/C2 (nmod, nsp, nX) for grain index ia and energy scale s."""
        X, d = self.X, self.d
        H, H1, H2 = (self.pad(X[k][ia].astype(float)) for k in ("H", "H1", "H2"))
        def bc(Hx, cen, w):
            cum = np.concatenate([np.zeros(Hx.shape[:-1] + (1,)), np.cumsum(Hx, axis=-1)], axis=-1)
            sh = np.log10(s)
            f = lambda x: np.apply_along_axis(lambda c: np.interp(x - sh, AN.EDGES, c), -1, cum)
            return f(cen + w / 2) - f(cen - w / 2)
        B = bc(H, d["cJ"], 0.1)
        xm = d["xm"]; cx, wx = 0.5 * (xm.lgE_lo.values + xm.hi.values), xm.hi.values - xm.lgE_lo.values
        return B, bc(H, cx, wx), bc(H1, cx, wx), bc(H2, cx, wx)

    def xmax_pars(self, s):
        pr, l = self.pr, self.d["xm"].lgE_mean.values - np.log10(s) - 19.0
        fE = pr.xi - pr.D / np.log(10) + pr.delta * l
        return pr.X0 + pr.D * l, fE, pr.p0 + pr.p1 * l + pr.p2 * l * l, pr.a0 + pr.a1 * l, pr.b

    def objective(self, u, B, C0, C1, C2, G, xp, s):
        n = np.exp(u)
        mu = np.maximum(n @ B, 1e-12); N = self.d["NJ"]
        DJ = 2 * np.sum(mu - N + np.where(N > 0, N * np.log(np.maximum(N, 1e-300) / mu), 0.0))
        c0 = np.maximum(n @ C0, 1e-300); m1 = (n @ C1) / c0; m2 = (n @ C2) / c0
        Xp, fE, s2p, a, b = xp
        Xm = Xp + fE * m1
        var = np.maximum(m2 - m1 ** 2, 0.0)
        Sm = np.sqrt(np.maximum(s2p * (1 + a * m1 + b * m2) + fE ** 2 * var, 1.0))
        DX = np.sum(((Xm - self.Xobs) / self.eX) ** 2)
        DS = np.sum(((Sm - self.Sobs) / self.eS) ** 2) if self.use_sigma else 0.0
        F = (n @ G) / EXPOSURE
        pen = 0.0
        for j, e in enumerate((10, 20, 40)):
            pen += PEN * max(0.0, np.log(max(F[j], 1e-300) / self.lim[e])) ** 2
        return DJ + DX + DS + pen, (DJ, DX, DS, pen, F / np.array([self.lim[e] for e in (10, 20, 40)]))

    def fit_one(self, B, C0, C1, C2, G, xp, s, u0=None):
        if u0 is None:
            w = 1.0 / np.sqrt(np.maximum(self.d["NJ"], 1.0))
            x, _ = nnls((B * w).T, self.d["NJ"] * w)
            tot = max(x.sum(), 1e-300)
            u0 = np.log(np.maximum(x, 1e-4 * tot))
        f = lambda u: self.objective(u, B, C0, C1, C2, G, xp, s)[0]
        lo = u0.max() - 40
        r = minimize(f, u0, method="L-BFGS-B", bounds=[(lo, u0.max() + 15)] * len(u0), options=dict(maxiter=500))
        best = r
        for k in range(len(u0)):                       # restarts: each species boosted, to escape local minima
            u1 = r.x.copy(); u1[k] = max(u1[k], np.log(np.exp(r.x).sum() * 0.3))
            r2 = minimize(f, u1, method="L-BFGS-B", bounds=[(lo, u0.max() + 15)] * len(u0), options=dict(maxiter=500))
            if r2.fun < best.fun - 1e-6:
                best = r2
        return best


_CACHE = {}


def load_export(path):
    """Decompress each array once per process (np.load of an .npz decompresses on every access)."""
    if path not in _CACHE:
        with np.load(path) as z:
            _CACHE[path] = {k: z[k] for k in z.files}
    return _CACHE[path]


def work(args):
    exp_path, ia, hadronic, lo, use_sigma, xshift, escales = args
    X = load_export(exp_path)
    d = load_data(lo); F = Fitter(X, d, par(hadronic), use_sigma, xshift)
    ph_e, ph_s = X["ph_thr_EeV"], X["ph_escale"]
    out, preds = [], {}
    for s in escales:
        B, C0, C1, C2 = F.binned(ia, s)
        cols = [int(np.where(np.isclose(ph_e, e) & np.isclose(ph_s, s))[0][0]) for e in (10, 20, 40)]
        Gs = X["G"][ia][:, :, cols].astype(float)
        xp = F.xmax_pars(s)
        for im, mo in enumerate(X["models"]):
            r = F.fit_one(B[im], C0[im], C1[im], C2[im], Gs[im], xp, s)
            tot, (DJ, DX, DS, pen, R) = F.objective(r.x, B[im], C0[im], C1[im], C2[im], Gs[im], xp, s)
            n = np.exp(r.x); fr = n / n.sum()
            row = dict(log_a=float(X["log_a"][ia]), model=str(mo), gamma=float(X["gamma"][im]), logR=float(X["logR"][im]),
                       escale=round(float(s), 4), D=tot, D_J=DJ, D_X=DX, D_S=DS, pen=pen, ok=bool(r.success),
                       R10=R[0], R20=R[1], R40=R[2])
            for js, sp in enumerate(X["species"]):
                row[f"f_{sp}"] = fr[js]
            out.append(row)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--export", default="mixed_export_asym.npz")
    ap.add_argument("--out", default="mixed_fit")
    ap.add_argument("--hadronic", default="EPOS-LHC")
    ap.add_argument("--lo", type=float, default=18.7)
    ap.add_argument("--no-sigma", action="store_true")
    ap.add_argument("--xshift", type=float, default=0.0)
    ap.add_argument("--escale", default="all")
    ap.add_argument("--procs", type=int, default=max(1, (os.cpu_count() or 2) - 2))
    ap.add_argument("--ia", default=None, help="comma list of grain indices (default all)")
    ap.add_argument("--part", default=None, help="worker mode: write fits for --ia to this CSV and exit")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    X = load_export(a.export)
    esc = C.ESCALE if a.escale == "all" else (1.0,)
    ias = range(len(X["log_a"])) if a.ia is None else [int(x) for x in a.ia.split(",")]
    t0 = time.time()
    if a.part:                                         # worker
        rows = [r for ia in ias for r in work((a.export, ia, a.hadronic, a.lo, not a.no_sigma, a.xshift, esc))]
        pd.DataFrame(rows).to_csv(a.part, index=False)
        return
    # parent: split grain indices over worker subprocesses (multiprocessing pipes are not available everywhere)
    ias = list(ias); nproc = max(1, min(a.procs, len(ias)))
    chunks = [ias[i::nproc] for i in range(nproc)]
    base = [sys.executable, os.path.abspath(__file__), "--export", a.export, "--hadronic", a.hadronic, "--lo", str(a.lo),
            "--xshift", str(a.xshift), "--escale", a.escale] + (["--no-sigma"] if a.no_sigma else [])
    procs = []
    for i, ch in enumerate(chunks):
        part = os.path.join(a.out, f"_part{i}.csv")
        procs.append((subprocess.Popen(base + ["--ia", ",".join(map(str, ch)), "--part", part]), part))
    for p, _ in procs:
        if p.wait() != 0:
            sys.exit("a fit worker failed")
    df = pd.concat([pd.read_csv(part) for _, part in procs], ignore_index=True)
    for _, part in procs:
        os.remove(part)
    df["hadronic"], df["lo"], df["use_sigma"], df["xshift"] = a.hadronic, a.lo, not a.no_sigma, a.xshift
    df.to_csv(os.path.join(a.out, "fits.csv"), index=False)
    prof = df.loc[df.groupby("log_a", dropna=False).D.idxmin()].sort_values("log_a", na_position="first")
    prof.to_csv(os.path.join(a.out, "profile.csv"), index=False)
    print(f"[fit] {len(df)} fits in {time.time() - t0:.0f} s")
    print(prof[["log_a", "model", "escale", "D", "D_J", "D_X", "D_S", "pen"]].head(5).to_string(index=False))


if __name__ == "__main__":
    main()
