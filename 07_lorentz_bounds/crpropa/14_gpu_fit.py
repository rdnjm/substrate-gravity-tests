#!/usr/bin/env python3
"""Batched GPU (PyTorch) refit of the mixed-composition objective of 10_mixed_fit.py, for many
(source model, energy scale, grain size) combinations and many pseudo-datasets at once.

    python 14_gpu_fit.py bench-real --out toys                 # refit real data, compare with stored CPU deviances
    python 14_gpu_fit.py bench-toys --out toys --cpu toys/toys_d10.csv --ntoy 5   # compare with CPU pseudo-data fits
    python 14_gpu_fit.py run --out toys --dmax-sub 50 --ntoy 10 --tag gpu_d50   # profiles for pseudo-data

Objective: identical to Fitter.objective (Poisson spectrum deviance, Gaussian <Xmax> and sigma(Xmax), photon penalty).
Optimiser: per-problem damped Newton in the five log-normalisations, with exact 5x5 Hessians from autograd,
'saddle-free' eigenvalue modification |w| + lambda, step acceptance only if the objective decreases, and the same
start (weighted NNLS), bounds [u0max - 40, u0max + 15] and five species-boost restarts as Fitter.fit_one.
Pseudo-data are generated exactly as in 12_toys.py (same truths, same seeds), so fits are paired with the CPU run.
Default precision float64.
"""
import argparse, importlib.util, os, sys, time
import numpy as np
import pandas as pd
import torch
from scipy.optimize import nnls

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
_s = importlib.util.spec_from_file_location("toys12", os.path.join(HERE, "12_toys.py"))
TY = importlib.util.module_from_spec(_s); _s.loader.exec_module(TY)
MF = TY.MF
EXPOSURE, PEN = MF.EXPOSURE, MF.PEN
PH_SCALE = 1.0   # --ph-scale: photon yield multiplier for the penalty (0 = no photon constraint)
HYPS = ["li", "-0.5", "-0.4", "-0.3"]          # order fixes the seeds, as in 12_toys.py


class GPUFit:
    def __init__(self, T, idx, device, dtype=torch.float64):
        self.T, self.idx, self.dev, self.dt = T, np.asarray(idx), device, dtype
        tt = lambda a: torch.as_tensor(np.array(a, dtype=float), device=device, dtype=dtype)
        A = T.A
        self.B, self.C0, self.C1, self.C2, self.G = (tt(A[k][self.idx]) for k in ("B", "C0", "C1", "C2", "G"))
        s = T.meta.escale.values[self.idx].astype(float)
        xp = [T.xp[float(si)] for si in s]                       # (Xp, fE, s2p, a, b) per combination
        self.Xp, self.fE, self.s2p, self.a = (tt(np.stack([np.broadcast_to(x[j], x[0].shape) for x in xp])) for j in range(4))
        self.b = tt(np.stack([np.broadcast_to(x[4], x[0].shape) for x in xp]))
        self.eX, self.eS = tt(T.F.eX), tt(T.F.eS)
        self.lim = tt([T.F.lim[e] for e in (10, 20, 40)]) / (PH_SCALE if PH_SCALE > 0 else 1.0)   # yield x s == limit / s
        self.use_sigma = T.F.use_sigma
        self.nonfinite = 0

    # ---- objective for u of shape (nt, n, R, 5); data N (nt, nJ), Xo, So (nt, nX)
    def f(self, u, N, Xo, So):
        n = torch.exp(u)
        mu = torch.clamp(torch.einsum("tnrs,nsj->tnrj", n, self.B), min=1e-12)
        Nb = N[:, None, None, :]
        logt = torch.where(Nb > 0, Nb * torch.log(torch.clamp(Nb, min=1e-300) / mu), torch.zeros_like(mu))
        DJ = 2 * torch.sum(mu - Nb + logt, dim=-1)
        c0 = torch.clamp(torch.einsum("tnrs,nsx->tnrx", n, self.C0), min=1e-300)
        m1 = torch.einsum("tnrs,nsx->tnrx", n, self.C1) / c0
        m2 = torch.einsum("tnrs,nsx->tnrx", n, self.C2) / c0
        Xp, fE, s2p, a, b = (x[None, :, None, :] for x in (self.Xp, self.fE, self.s2p, self.a, self.b))
        Xm = Xp + fE * m1
        var = torch.clamp(m2 - m1 ** 2, min=0.0)
        Sm = torch.sqrt(torch.clamp(s2p * (1 + a * m1 + b * m2) + fE ** 2 * var, min=1.0))
        DX = torch.sum(((Xm - Xo[:, None, None, :]) / self.eX) ** 2, dim=-1)
        DS = torch.sum(((Sm - So[:, None, None, :]) / self.eS) ** 2, dim=-1) if self.use_sigma else 0.0
        F = torch.einsum("tnrs,nsk->tnrk", n, self.G) / EXPOSURE
        pen = (PEN if PH_SCALE > 0 else 0.0) * torch.sum(torch.clamp(torch.log(torch.clamp(F, min=1e-300) / self.lim), min=0.0) ** 2, dim=-1)
        return DJ + DX + DS + pen

    def grad_hess(self, u, N, Xo, So):
        u = u.detach().requires_grad_(True)
        f = self.f(u, N, Xo, So)
        g, = torch.autograd.grad(f.sum(), u, create_graph=True)
        H = torch.stack([torch.autograd.grad(g[..., k].sum(), u, retain_graph=(k < 4))[0] for k in range(5)], dim=-2)
        return f.detach(), g.detach(), H.detach()

    def newton(self, u, lo, hi, N, Xo, So, maxit=300, tol=1e-10):
        lam = torch.full(u.shape[:-1], 1e-3, device=self.dev, dtype=self.dt)
        f, g, H = self.grad_hess(u, N, Xo, So)
        stall = torch.zeros(u.shape[:-1], device=self.dev, dtype=torch.int32)
        eye = torch.eye(5, device=self.dev, dtype=self.dt)
        for it in range(maxit):
            Hs = 0.5 * (H + H.transpose(-1, -2))
            bad = ~torch.isfinite(Hs).all(dim=-1).all(dim=-1)
            if bool(bad.any()):
                self.nonfinite += int(bad.sum())
                Hs = torch.where(bad[..., None, None], torch.zeros_like(Hs), Hs)
            flat = Hs.reshape(-1, 5, 5)
            parts = [torch.linalg.eigh(flat[i:i + 16384]) for i in range(0, flat.shape[0], 16384)]
            w = torch.cat([q[0] for q in parts]).reshape(Hs.shape[:-1]); V = torch.cat([q[1] for q in parts]).reshape(Hs.shape)
            wm = torch.abs(w) + lam[..., None]
            step = -(V @ ((V.transpose(-1, -2) @ g[..., None]).squeeze(-1) / wm)[..., None]).squeeze(-1)
            un = torch.minimum(torch.maximum(u + step, lo[..., None]), hi[..., None])
            with torch.no_grad():
                fn = self.f(un, N, Xo, So)
            acc = fn < f
            imp = torch.where(acc, f - fn, torch.zeros_like(f))
            u = torch.where(acc[..., None], un, u)
            lam = torch.where(acc, torch.clamp(lam * 0.3, min=1e-9), lam * 10.0)
            small = imp <= tol * torch.clamp(f.abs(), min=1.0)
            stall = torch.where(small, stall + 1, torch.zeros_like(stall))
            if bool((stall >= 4).all()):
                break
            upd = acc
            if bool(upd.any()):
                f2, g2, H2 = self.grad_hess(u, N, Xo, So)
                f = torch.where(upd, f2, f); g = torch.where(upd[..., None], g2, g)
                H = torch.where(upd[..., None, None], H2, H)
        return u, f, it + 1

    def start(self, N):
        """Weighted NNLS start per (toy, combination), as Fitter.fit_one (CPU, scipy)."""
        Bn = self.T.A["B"][self.idx]
        u0 = np.empty((N.shape[0], len(self.idx), 5))
        for t in range(N.shape[0]):
            w = 1.0 / np.sqrt(np.maximum(N[t], 1.0))
            for i in range(len(self.idx)):
                x, _ = nnls((Bn[i] * w).T, N[t] * w)
                tot = max(x.sum(), 1e-300)
                u0[t, i] = np.log(np.maximum(x, 1e-4 * tot))
        return u0

    def fit(self, N, Xo, So):
        """N (nt, nJ), Xo, So (nt, nX) numpy. Returns D (nt, n) numpy = best over start + 5 restarts."""
        tt = lambda a: torch.as_tensor(np.asarray(a, float), device=self.dev, dtype=self.dt)
        Nt, Xt, St = tt(N), tt(Xo), tt(So)
        u0 = tt(self.start(N))[:, :, None, :]                              # (nt, n, 1, 5)
        lo = u0.max(dim=-1).values - 40; hi = u0.max(dim=-1).values + 15
        u1, f1, it1 = self.newton(u0, lo, hi, Nt, Xt, St)
        tot = torch.log(torch.exp(u1).sum(dim=-1, keepdim=True) * 0.3)    # (nt, n, 1, 1)
        R = u1.repeat(1, 1, 5, 1)
        k = torch.arange(5, device=self.dev)
        boost = torch.maximum(R[..., k, k], tot[..., 0, :].expand_as(R[..., k, k]))
        R[..., k, k] = boost
        lo5, hi5 = lo.expand(-1, -1, 5), hi.expand(-1, -1, 5)
        u2, f2, it2 = self.newton(R, lo5, hi5, Nt, Xt, St)
        best = torch.minimum(f1[..., 0], f2.min(dim=-1).values)
        return best.cpu().numpy(), (it1, it2)


def device():
    d = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print(f"[gpu] torch {torch.__version__}, device {d}" + (f" ({torch.cuda.get_device_name(0)})" if d.type == "cuda" else ""), flush=True)
    return d


def pseudo(T, h, t, seed=0):
    """Pseudo-data for hypothesis h, toy t: same truth and seed formula as 12_toys.run_worker (hyps order HYPS)."""
    k = -99.0 if h == "li" else round(float(h), 1)
    i, u = truth(T, k)
    mu, Xm, Sm = T.predict(i, u)
    rng = np.random.default_rng(10007 * (HYPS.index(h) + 1) + t + 1000003 * int(seed))
    N = rng.poisson(mu).astype(float)
    Xo = Xm + rng.normal(size=Xm.size) * T.F.eX
    So = Sm + rng.normal(size=Sm.size) * T.F.eS
    return N, Xo, So


TRUTH_ALT = None   # (escale, model): use this combination at grain key k as the truth instead of the best one
_TRUTH_CACHE = {}


def truth(T, k):
    """Truth for pseudo-data: best real-data combination at k (default), or the --truth-alt combination at k,
    in both cases refitted to the real data."""
    if (k, TRUTH_ALT) in _TRUTH_CACHE:
        return _TRUTH_CACHE[(k, TRUTH_ALT)]
    if TRUTH_ALT is None:
        i, u, _ = T.truth(k)
    else:
        es, mod = TRUTH_ALT
        T.set_data(T.N0, T.X0, T.S0)
        g = T.meta[(T.meta.k == k) & (np.abs(T.meta.escale - es) < 1e-6) & (T.meta.model == mod)]
        assert len(g) >= 1, f"no combination for k={k}, escale={es}, model={mod}"
        i = int(g.D_real.idxmin()); _, u = T.fit(i)
        print(f"[truth-alt] k={k}: row {i}, escale {es}, model {mod}, D_real {float(T.meta.D_real.iloc[i]):.3f}", flush=True)
    _TRUTH_CACHE[(k, TRUTH_ALT)] = (i, u)
    return i, u


def chunks(n, size):
    return [np.arange(i, min(i + size, n)) for i in range(0, n, size)]


def bench_real(a):
    dev = device(); T = TY.Toy(a.out)
    idx = np.arange(len(T.meta)); t0 = time.time()
    D = np.concatenate([GPUFit(T, c, dev).fit(T.N0[None], T.X0[None], T.S0[None])[0][0] for c in chunks(len(idx), a.chunk)])
    if dev.type == "cuda": torch.cuda.synchronize()
    dt = time.time() - t0
    m = T.meta.copy(); m["D_gpu"] = D; m["diff"] = m.D_gpu - m.D_real
    m.to_csv(os.path.join(a.out, "gpu_bench_real.csv"), index=False)
    prof = m.groupby("k").agg(D_real=("D_real", "min"), D_gpu=("D_gpu", "min"))
    prof["diff"] = prof.D_gpu - prof.D_real
    print(f"[bench-real] {len(m)} fits in {dt:.1f} s ({dt / len(m) * 1e3:.2f} ms/fit)")
    for lab, sel in (("all", m), ("dD_real<10", m[m.dD_real < 10])):
        print(f"  {lab:12s} n={len(sel)}  diff: min {sel['diff'].min():+.4f}  max {sel['diff'].max():+.4f}  "
              f"|diff|>0.01: {(sel['diff'].abs() > 0.01).sum()}  >0.1: {(sel['diff'].abs() > 0.1).sum()}")
    print(f"  profile (min per grain size): max |diff| {prof['diff'].abs().max():.4f}")
    print(prof.round(4).to_string())


def load_pseudo(T, hyps, toys, data_path, seed=0):
    """Pseudo-data arrays per hypothesis: from a saved npz (exact pairing with the CPU run) or regenerated here."""
    out = {}
    if data_path:
        z = np.load(data_path)
        for h in hyps:
            ti = list(z["toys"]); sel = [ti.index(t) for t in toys]
            out[h] = (z[f"N_{h}"][sel], z[f"X_{h}"][sel], z[f"S_{h}"][sel])
    else:
        for h in hyps:
            data = [pseudo(T, h, t, seed) for t in toys]
            out[h] = tuple(np.stack([d[j] for d in data]) for j in range(3))
    return out


def profiles(T, dev, hyps, toys, sel, batch, data_path=None, seed=0, log_every=20):
    """Minimum deviance per grain size for each (hypothesis, toy); blocks of toys x combinations of about `batch` pairs."""
    rows = []
    P = load_pseudo(T, hyps, toys, data_path, seed)
    ks = T.meta.k.values
    cb = min(len(sel), batch); tb = max(1, batch // cb)
    cblocks = [sel[i:i + cb] for i in range(0, len(sel), cb)]
    fits = {c[0]: GPUFit(T, c, dev) for c in cblocks}
    nb, t0 = 0, time.time()
    for h in hyps:
        N, Xo, So = P[h]
        for j0 in range(0, len(toys), tb):
            js = slice(j0, j0 + tb)
            D = np.concatenate([fits[c[0]].fit(N[js], Xo[js], So[js])[0] for c in cblocks], axis=1)
            for jj, t in enumerate(toys[js]):
                s = pd.Series(D[jj]).groupby(ks[sel]).min()
                rows += [dict(hyp=h, toy=t, k=float(k), D=float(v)) for k, v in s.items()]
            nb += 1
            if nb % log_every == 0 or nb == 1:
                print(f"  [{h}] toys {j0}-{j0 + tb - 1} done, {time.time() - t0:.0f} s", flush=True)
    nf = sum(f.nonfinite for f in fits.values())
    print(f"  non-finite Hessians replaced: {nf}", flush=True)
    return pd.DataFrame(rows)


def bench_toys(a):
    dev = device(); T = TY.Toy(a.out)
    sel = np.where(T.meta.dD_real.values < 10)[0]
    toys = list(range(a.ntoy)); t0 = time.time()
    G = profiles(T, dev, HYPS, toys, sel, a.batch, a.data)
    dt = time.time() - t0
    C = pd.read_csv(a.cpu)
    m = G.merge(C, on=["hyp", "toy", "k"], suffixes=("_gpu", "_cpu"))
    m["diff"] = m.D_gpu - m.D_cpu
    for df, lab in ((G, "gpu"), (C, "cpu")):
        df["Delta"] = df.D - df.groupby(["hyp", "toy"]).D.transform("min")
    mm = G.merge(C, on=["hyp", "toy", "k"], suffixes=("_gpu", "_cpu"))
    mm["dDelta"] = mm.Delta_gpu - mm.Delta_cpu
    mm.to_csv(os.path.join(a.out, "gpu_bench_toys.csv"), index=False)
    nfit = len(sel) * len(toys) * len(HYPS)
    print(f"[bench-toys] {len(toys)} toys x {len(HYPS)} hypotheses x {len(sel)} combinations = {nfit} fits in {dt:.1f} s "
          f"({dt / nfit * 1e3:.2f} ms/fit)")
    print(f"  profile D: n={len(m)}  diff min {m['diff'].min():+.4f}  max {m['diff'].max():+.4f}  |diff|>0.01: {(m['diff'].abs() > 0.01).sum()}")
    print(f"  Delta:     max |diff| {mm.dDelta.abs().max():.4f}; where Delta_cpu<10: {mm[mm.Delta_cpu < 10].dDelta.abs().max():.4f}")


def run(a):
    dev = device(); T = TY.Toy(a.out)
    sel = np.where(T.meta.dD_real.values < a.dmax_sub)[0] if a.dmax_sub else np.arange(len(T.meta))
    toys = list(range(a.first, a.first + a.ntoy)); t0 = time.time()
    G = profiles(T, dev, a.hyp.split(","), toys, sel, a.batch, a.data, seed=a.seed)
    G.to_csv(os.path.join(a.out, f"{a.tag}.csv"), index=False)
    print(f"[run] {a.tag}: {len(toys)} toys, {len(sel)} combinations, {time.time() - t0:.0f} s")


def main():
    global PH_SCALE, TRUTH_ALT
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["bench-real", "bench-toys", "run"])
    ap.add_argument("--out", default="toys"); ap.add_argument("--cpu", default=None)
    ap.add_argument("--ntoy", type=int, default=5); ap.add_argument("--first", type=int, default=0)
    ap.add_argument("--hyp", default=",".join(HYPS)); ap.add_argument("--dmax-sub", type=float, default=None)
    ap.add_argument("--tag", default="gpu"); ap.add_argument("--chunk", type=int, default=6000)
    ap.add_argument("--batch", type=int, default=24000, help="toy x combination pairs per GPU block")
    ap.add_argument("--data", default=None, help="npz of pseudo-data written by 12_toys.py dump (exact pairing)")
    ap.add_argument("--ph-scale", type=float, default=1.0, help="photon-yield multiplier in the photon penalty; 0 removes it")
    ap.add_argument("--threads", type=int, default=2)
    ap.add_argument("--seed", type=int, default=0, help="seed offset for pseudo-data (0 = as 12_toys.py)")
    ap.add_argument("--truth-alt", default=None, help="'escale,model': alternative truth combination (same k as the hypothesis)")
    a = ap.parse_args()
    if a.truth_alt:
        es, mod = a.truth_alt.split(",", 1); TRUTH_ALT = (float(es), mod)
    PH_SCALE = a.ph_scale
    HYPS[:] = a.hyp.split(",")               # seed formula follows the requested hypothesis order
    torch.set_num_threads(a.threads)
    {"bench-real": bench_real, "bench-toys": bench_toys, "run": run}[a.mode](a)


if __name__ == "__main__":
    main()
