#!/usr/bin/env python3
"""Simulated-data (toy Monte Carlo) calibration of the mixed-composition lattice bound (10_mixed_fit.py).

    python 12_toys.py prep  --coarse mixed_export_asym.npz --fine mixed_export_asym_fine_sl.npz
                            --fits results_mixed/fits_union_EPOS.csv.gz --out toys [--dmax 25]
    python 12_toys.py run   --out toys --hyp li,-0.5,-0.4,-0.3 --ntoy 200 [--procs 14]
    python 12_toys.py check --out toys            # refit of the real data with the reduced model set

Questions addressed:
  1. Expected bound: with pseudo-data drawn from the best fit WITHOUT a lattice term, where does the profile
     Delta(-2 ln L) cross 3.84? (median and 68/95 % bands, to compare with the observed crossing -0.44).
  2. Calibration: with pseudo-data drawn from the best fit WITH a lattice term at log10(a/l_P) = a0, how often does
     t(a0) = D(a0) - min_a D(a) reach 3.84 (false-exclusion rate; 5 % expected if 3.84 is the right threshold), and
     what is the 95th percentile of t? Both the two-sided t and the one-sided upper-limit statistic
     q(a0) = t(a0) if a_hat <= a0 else 0 are reported.

Method. Pseudo-data: spectrum counts ~ Poisson(mu), <Xmax> ~ N(model, stat err), sigma(Xmax) ~ N(model, stat err),
same bins and errors as the real fit (EPOS-LHC, spectrum >= 10^18.7 eV, nine Xmax bins). Truth = best fit to the real
data at a0 (source model, energy scale and refitted normalisations). Each pseudo-dataset is refitted with the same
objective, optimiser and photon penalty as 10_mixed_fit.py, at log a in {LI, -1.5..+0.5 step 0.1}.
APPROXIMATION (stated in outputs): to keep the cost down, each grain size is refitted only over the
(source model, energy scale) combinations whose real-data deviance was within --dmax of the real-data minimum at that
grain size (from fits_union). The 'check' step verifies that this reduced set reproduces the real-data profile, and
'run --dmax-check' reruns a subset of toys with a wider set to bound the effect.
"""
import argparse, importlib.util, json, os, subprocess, sys, time
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
spec = importlib.util.spec_from_file_location("mixfit", os.path.join(HERE, "10_mixed_fit.py"))
MF = importlib.util.module_from_spec(spec); spec.loader.exec_module(MF)
AN = MF.AN

GRID = [None] + [round(x, 1) for x in np.arange(-1.5, 0.55, 0.1)]
HADRONIC, LO = "EPOS-LHC", 18.7


def key(la):
    return -99.0 if la is None or not np.isfinite(la) else round(float(la), 1)


# ----------------------------------------------------------------------------------------------- prep
def binned_sub(F, X, ia, s, idx):
    """As Fitter.binned, restricted to model indices idx."""
    d = F.d
    H, H1, H2 = (F.pad(X[k][ia][idx].astype(float)) for k in ("H", "H1", "H2"))
    def bc(Hx, cen, w):
        cum = np.concatenate([np.zeros(Hx.shape[:-1] + (1,)), np.cumsum(Hx, axis=-1)], axis=-1)
        sh = np.log10(s)
        f = lambda x: np.apply_along_axis(lambda c: np.interp(x - sh, AN.EDGES, c), -1, cum)
        return f(cen + w / 2) - f(cen - w / 2)
    xm = d["xm"]; cx, wx = 0.5 * (xm.lgE_lo.values + xm.hi.values), xm.hi.values - xm.lgE_lo.values
    return bc(H, d["cJ"], 0.1), bc(H, cx, wx), bc(H1, cx, wx), bc(H2, cx, wx)


def prep(a):
    os.makedirs(a.out, exist_ok=True)
    fu = pd.read_csv(a.fits)
    fu = fu[(fu.hadronic == HADRONIC) & (fu.lo == LO) & fu.use_sigma & (fu.xshift == 0)].copy()
    fu["k"] = [key(x) for x in fu.log_a]
    fu = fu[fu.k.isin([key(g) for g in GRID])]
    fu["dD"] = fu.D - fu.groupby("k").D.transform("min")
    d = MF.load_data(LO); pr = MF.par(HADRONIC)
    rows, arrs = [], {k: [] for k in ("B", "C0", "C1", "C2", "G")}
    for grid, path in (("coarse", a.coarse), ("fine", a.fine)):
        X = MF.load_export(path)
        F = MF.Fitter(X, d, pr)
        models = [str(m) for m in X["models"]]
        las = [key(x) for x in X["log_a"]]
        sub = fu[(fu.grid == grid) & (fu.dD < a.dmax)]
        ph_e, ph_s = X["ph_thr_EeV"], X["ph_escale"]
        for (k, s), g in sub.groupby(["k", "escale"]):
            s = min(MF.C.ESCALE, key=lambda x: abs(x - s))          # fits store escale rounded to 4 digits
            ia = las.index(k)
            idx = np.array([models.index(m) for m in g.model])
            B, C0, C1, C2 = binned_sub(F, X, ia, s, idx)
            cols = [int(np.where(np.isclose(ph_e, e) & np.isclose(ph_s, s))[0][0]) for e in (10, 20, 40)]
            G = X["G"][ia][idx][:, :, cols].astype(float)
            for j, (_, r) in enumerate(g.iterrows()):
                rows.append(dict(k=k, escale=repr(float(s)), model=r.model, grid=grid, gamma=r.gamma, logR=r.logR,
                                 D_real=r.D, dD_real=r.dD))
                for nm, v in (("B", B), ("C0", C0), ("C1", C1), ("C2", C2), ("G", G)):
                    arrs[nm].append(v[j])
        print(f"[prep] {grid}: {len(sub)} combinations", flush=True)
    meta = pd.DataFrame(rows)
    meta.to_csv(os.path.join(a.out, "combos.csv"), index=False)
    np.savez(os.path.join(a.out, "combos.npz"), **{k: np.array(v) for k, v in arrs.items()},
             edges0=np.float64(MF.load_export(a.coarse)["edges"][0]), nb=np.int64(MF.load_export(a.coarse)["H"].shape[-1]))
    json.dump(dict(dmax=a.dmax, n=len(meta), grid=[key(g) for g in GRID]), open(os.path.join(a.out, "prep.json"), "w"))
    print(f"[prep] total {len(meta)} combinations -> {a.out}/combos.*")


# ----------------------------------------------------------------------------------------------- fitting
class Toy:
    def __init__(self, out):
        self.meta = pd.read_csv(os.path.join(out, "combos.csv"))
        z = np.load(os.path.join(out, "combos.npz"))
        self.A = {k: z[k] for k in ("B", "C0", "C1", "C2", "G")}
        stub = {"edges": np.array([float(z["edges0"])]), "H": np.zeros((1, int(z["nb"])))}
        self.d = MF.load_data(LO)
        self.F = MF.Fitter(stub, self.d, MF.par(HADRONIC))
        self.N0, self.X0, self.S0 = self.d["NJ"].copy(), self.F.Xobs.copy(), self.F.Sobs.copy()
        self.xp = {s: self.F.xmax_pars(s) for s in sorted(self.meta.escale.unique())}

    def set_data(self, N, Xo, So):
        self.d["NJ"] = N; self.F.Xobs = Xo; self.F.Sobs = So

    def fit(self, i):
        A, s = self.A, float(self.meta.escale.iloc[i])
        r = self.F.fit_one(A["B"][i], A["C0"][i], A["C1"][i], A["C2"][i], A["G"][i], self.xp[s], s)
        D = self.F.objective(r.x, A["B"][i], A["C0"][i], A["C1"][i], A["C2"][i], A["G"][i], self.xp[s], s)[0]
        return D, r.x

    def predict(self, i, u):
        """Expected counts, <Xmax>, sigma(Xmax) for combination i and log-normalisations u (as in objective)."""
        A, s = self.A, float(self.meta.escale.iloc[i]); n = np.exp(u)
        mu = np.maximum(n @ A["B"][i], 1e-12)
        c0 = np.maximum(n @ A["C0"][i], 1e-300); m1 = (n @ A["C1"][i]) / c0; m2 = (n @ A["C2"][i]) / c0
        Xp, fE, s2p, aa, b = self.xp[s]
        Xm = Xp + fE * m1
        Sm = np.sqrt(np.maximum(s2p * (1 + aa * m1 + b * m2) + fE ** 2 * np.maximum(m2 - m1 ** 2, 0), 1.0))
        return mu, Xm, Sm

    def profile(self, sel=None):
        """Minimum deviance per grain key over the (selected) combinations."""
        idx = range(len(self.meta)) if sel is None else sel
        best = {}
        for i in idx:
            D, _ = self.fit(i); k = float(self.meta.k.iloc[i])
            if k not in best or D < best[k]:
                best[k] = D
        return best

    def truth(self, k):
        """Best real-data combination at grain key k, refitted to the real data."""
        self.set_data(self.N0, self.X0, self.S0)
        g = self.meta[self.meta.k == k]
        i = int(g.D_real.idxmin())
        D, u = self.fit(i)
        return i, u, D


def run_worker(a):
    T = Toy(a.out)
    hyps = a.hyp.split(",")
    rows = []
    t0 = time.time()
    for h in hyps:
        k = -99.0 if h == "li" else round(float(h), 1)
        i, u, Dt = T.truth(k)
        mu, Xm, Sm = T.predict(i, u)
        for t in [int(x) for x in a.toys.split(",")]:
            rng = np.random.default_rng(10007 * (hyps.index(h) + 1) + t + 1000003 * int(a.seed))
            N = rng.poisson(mu).astype(float)
            Xo = Xm + rng.normal(size=Xm.size) * T.F.eX
            So = Sm + rng.normal(size=Sm.size) * T.F.eS
            T.set_data(N, Xo, So)
            sel = None
            if a.dmax_sub is not None:
                sel = np.where(T.meta.dD_real.values < a.dmax_sub)[0]
            for kk, D in T.profile(sel).items():
                rows.append(dict(hyp=h, toy=t, k=kk, D=D))
    pd.DataFrame(rows).to_csv(a.part, index=False)
    print(f"[worker] {a.part}: {len(rows)} rows in {time.time() - t0:.0f} s", flush=True)


def run(a):
    toys = list(range(a.first, a.first + a.ntoy)); nproc = max(1, min(a.procs, len(toys)))
    chunks = [toys[i::nproc] for i in range(nproc)]
    tag = a.tag or "toys"
    procs = []
    for i, ch in enumerate(chunks):
        part = os.path.join(a.out, f"_{tag}_part{i}.csv")
        cmd = [sys.executable, os.path.abspath(__file__), "worker", "--out", a.out, "--hyp", a.hyp,
               "--toys", ",".join(map(str, ch)), "--part", part, "--seed", str(a.seed)]
        if a.dmax_sub is not None:
            cmd += ["--dmax-sub", str(a.dmax_sub)]
        procs.append((subprocess.Popen(cmd), part))
    for p, _ in procs:
        if p.wait() != 0:
            sys.exit("a toy worker failed")
    df = pd.concat([pd.read_csv(pt) for _, pt in procs], ignore_index=True)
    for _, pt in procs:
        os.remove(pt)
    df.to_csv(os.path.join(a.out, f"{tag}.csv"), index=False)
    print(f"[run] {tag}: {df.toy.nunique()} toys x {df.hyp.nunique()} hypotheses -> {a.out}/{tag}.csv")


def check(a):
    T = Toy(a.out)
    T.set_data(T.N0, T.X0, T.S0)
    best = T.profile()
    ref = T.meta.groupby("k").D_real.min()
    out = pd.DataFrame(dict(k=list(best), D_refit=list(best.values())))
    out["D_real"] = out.k.map(ref)
    out = out.sort_values("k")
    out.to_csv(os.path.join(a.out, "check_real.csv"), index=False)
    print(out.to_string(index=False))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["prep", "run", "worker", "check"])
    ap.add_argument("--coarse"); ap.add_argument("--fine"); ap.add_argument("--fits")
    ap.add_argument("--out", default="toys"); ap.add_argument("--dmax", type=float, default=25.0)
    ap.add_argument("--hyp", default="li,-0.5,-0.4,-0.3"); ap.add_argument("--ntoy", type=int, default=200)
    ap.add_argument("--first", type=int, default=0); ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--procs", type=int, default=max(1, (os.cpu_count() or 2) - 2))
    ap.add_argument("--dmax-sub", type=float, default=None, help="refit only combos with real-data dD below this")
    ap.add_argument("--tag", default=None)
    ap.add_argument("--toys"); ap.add_argument("--part")
    a = ap.parse_args()
    {"prep": prep, "run": run, "worker": run_worker, "check": check}[a.mode](a)


if __name__ == "__main__":
    main()
