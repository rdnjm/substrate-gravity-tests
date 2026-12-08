"""
Substrate toy model v8 -- ground-state setting (Run 2). See prereg_run2_groundstate.md.

Ring of N qubits, H = sum_b J_b Z_b Z_{b+1} + h sum_i X_i (J = 1, h = 1.05). Exact ground state (Lanczos),
exact real-time evolution (Krylov). Geometry = two-site mutual information (reuses v7 primitives).

Stage A : benchmarks (free-fermion E0, central charge c = 1/2, light-cone velocity v_max = 2).
Stage BC: second-order response forms Q_p(t) of the MI geometry vs the energy form M for equal-disturbance
          Z2-odd kicks on qubits (0,1); one-way (alpha = 0), write-back (couplings follow bond MI), and
          permuted-feedback controls.
Run:  python substrate_groundstate_v8.py --stage A
      python substrate_groundstate_v8.py --stage BC --sizes 10 12 14 16 --procs 5
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import sys, argparse, json, time
sys.path.append(os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import scipy.sparse as sp, scipy.sparse.linalg as spla
from scipy.linalg import expm, eigh
import substrate_toy_model_v7 as v7

J, H_FIELD = 1.0, 1.05
X, Y, Z, I2 = v7.X, v7.Y, v7.Z, v7.I2
THETA = 0.02
DT_FB = 0.05
ALPHAS = [-0.5, -0.25, 0.0, 0.25, 0.5]
N_PERM = 3

# ---------------- Hamiltonian ----------------
_cache = {}
def parts(N, h=H_FIELD):
    key = (N, h)
    if key not in _cache:
        dim = 2 ** N; idx = np.arange(dim)
        z = 1 - 2 * ((idx[:, None] >> (N - 1 - np.arange(N))) & 1)       # site 0 = most significant bit
        ZZ = np.stack([z[:, i] * z[:, (i + 1) % N] for i in range(N)]).astype(float)
        HX = sum(sp.csr_matrix((np.ones(dim), (idx, idx ^ (1 << (N - 1 - i)))), shape=(dim, dim)) for i in range(N))
        _cache[key] = (ZZ, (h * HX).tocsr())
    return _cache[key]

def ham(N, Jb=None, h=H_FIELD):
    ZZ, HX = parts(N, h)
    Jb = np.full(N, J) if Jb is None else np.asarray(Jb)
    return (sp.diags(Jb @ ZZ) + HX).tocsr()

def ground_state(N, h=H_FIELD, Jv=J):
    H = ham(N, np.full(N, Jv), h)
    w, v = spla.eigsh(H, k=2, which="SA", tol=1e-13)
    o = np.argsort(w); g = v[:, o[0]].astype(complex)
    g /= np.linalg.norm(g)
    return float(w[o[0]]), float(w[o[1]] - w[o[0]]), g, H

def E0_free(N, h=H_FIELD, Jv=J):
    k = np.pi * (2 * np.arange(N) + 1) / N
    return float(-np.sum(np.sqrt(Jv ** 2 + h ** 2 - 2 * Jv * h * np.cos(k))))

def block_entropy_nats(psi, N, l):
    s = np.linalg.svd(psi.reshape(2 ** l, -1), compute_uv=False) ** 2
    s = s[s > 1e-14]
    return float(-np.sum(s * np.log(s)))

def bond_mi(psi, N):
    S1 = [v7.vn_entropy(v7.rdm(psi, [i], N)) for i in range(N)]
    return np.array([S1[i] + S1[(i + 1) % N] - v7.vn_entropy(v7.rdm(psi, [i, (i + 1) % N], N)) for i in range(N)])

# ---------------- Stage A ----------------
def stage_A(sizes=(10, 12, 14, 16, 18)):
    out = {"E0": [], "c": [], "lightcone": []}
    for N in sizes:
        E0, gap, g, H = ground_state(N)
        out["E0"].append(dict(N=N, E0=E0, E0_free=E0_free(N), diff=E0 - E0_free(N), gap=gap))
        for h in (1.0, H_FIELD):
            _, _, gc, _ = ground_state(N, h=h)
            ls = np.arange(2, N - 1)
            x = np.log(N / np.pi * np.sin(np.pi * ls / N)); S = [block_entropy_nats(gc, N, l) for l in ls]
            slope, c1 = np.polyfit(x, S, 1)
            out["c"].append(dict(N=N, h=h, c=3 * slope, c1=c1))
    # light cone at h = 1.05, X kick on site 0, first-order response
    for N in [s for s in sizes if s >= 12]:
        E0, gap, g, H = ground_state(N)
        I0 = v7.mutual_info(g, N)
        th = 1e-3
        ts = np.arange(0.1, N / 4 + 1e-9, 0.1)
        resp = []
        for s in (+1, -1):
            p = v7.apply1(g, expm(-1j * s * th * X), 0, N); prev = 0.0; rr = []
            for t in ts:
                p = spla.expm_multiply(-1j * (t - prev) * H, p); prev = t
                rr.append(bond_mi(p, N) - bond_mi(g, N))
            resp.append(np.array(rr))
        # DEVIATION from pre-registration: probe = MI of bond (r, r+1), which excludes the kicked site.
        # The pre-registered probe dI(0, r) contains site 0 and responds at t = 0+ for every r.
        lin = np.abs(resp[0] - resp[1]) / (2 * th)                    # |dI(r,r+1)/dtheta|, shape (t, N)
        rs = np.arange(2, N // 2); tr = []
        for r in rs:
            a = lin[:, r]; k = np.argmax(a >= 0.1 * a.max()); tr.append(ts[k])
        slope = np.polyfit(rs, tr, 1)[0]
        out["lightcone"].append(dict(N=N, v_front=1 / slope, r=rs.tolist(), t_arrival=list(map(float, tr))))
    return out

# ---------------- kicks and forms ----------------
GO = [np.kron(Y, I2), np.kron(Z, I2), np.kron(I2, Y), np.kron(I2, Z)]       # Z2-odd generators on (0,1)

def whiten(g, N):
    rho = v7.rdm(g, [0, 1], N)
    ev = np.array([np.real(np.trace(rho @ G)) for G in GO])
    C = np.array([[np.real(np.trace(rho @ (A @ B + B @ A))) / 2 for B in GO] for A in GO]) - np.outer(ev, ev)
    w, V = eigh(C)
    return (V / np.sqrt(w)) @ V.T, float(w.min())

def quad_form_local(g, N, Kw, O4):
    """Second-order form of <O> under exp(-i theta K): P_ab = Re<K_a O K_b> - Re<{K_a,K_b} O>/2 (4-site RDM)."""
    rho = v7.rdm(g, [N - 1, 0, 1, 2], N)
    K4 = [np.kron(np.kron(I2, K), I2) for K in Kw]
    P = np.zeros((4, 4))
    for a in range(4):
        for b in range(4):
            P[a, b] = np.real(np.trace(rho @ K4[a] @ O4 @ K4[b])) - np.real(np.trace(rho @ (K4[a] @ K4[b] + K4[b] @ K4[a]) @ O4)) / 2
    return (P + P.T) / 2

def op4(P, pos):
    ops = [I2] * 4; ops[pos] = P; out = ops[0]
    for o in ops[1:]:
        out = np.kron(out, o)
    return out

PLACEBO_OPS = {"X0": op4(X, 1), "X1": op4(X, 2), "X0X1": op4(X, 1) @ op4(X, 2), "Y0Y1": op4(Y, 1) @ op4(Y, 2)}

def kick_dirs():
    d = [np.eye(4)[a] for a in range(4)]
    d += [(np.eye(4)[a] + np.eye(4)[b]) / np.sqrt(2) for a in range(4) for b in range(a + 1, 4)]
    r = np.random.default_rng(11).normal(size=(12, 4)); d += list(r / np.linalg.norm(r, axis=1, keepdims=True))
    return d

def make_perms(N, n=N_PERM, seed=5):
    rng = np.random.default_rng([seed, N]); out = []
    while len(out) < n:
        p = rng.permutation(N)
        if np.all(p != np.arange(N)):
            out.append(p)
    return out

def evolve(psi, N, alpha, src, I0b, t_rec):
    """Evolve; couplings J_b = J (1 + alpha (I_src(b) - I0) / I0) updated every DT_FB. Returns MI at t_rec."""
    out = []; t = 0.0
    if alpha == 0.0:
        H = ham(N)
        for tr in t_rec:
            psi = spla.expm_multiply(-1j * (tr - t) * H, psi); t = tr
            out.append(v7.mutual_info(psi, N))
        return out, psi
    n_steps = int(round(t_rec[-1] / DT_FB)); rec = {int(round(tr / DT_FB)) for tr in t_rec}
    for s in range(1, n_steps + 1):
        Ib = bond_mi(psi, N)
        Jb = J * (1 + alpha * (Ib[src] - I0b[src]) / I0b[src])
        psi = spla.expm_multiply(-1j * DT_FB * ham(N, Jb), psi)
        if s in rec:
            out.append(v7.mutual_info(psi, N))
    return out, psi

def run_config(args):
    N, alpha, ctrl = args          # ctrl = None (write-back / one-way) or permutation index
    t0 = time.time()
    E0, gap, g, H = ground_state(N)
    I_gs = v7.mutual_info(g, N); I0b = bond_mi(g, N)
    Wm, cmin = whiten(g, N)
    Kw = [sum(Wm[b, a] * GO[b] for b in range(4)) for a in range(4)]
    src = np.arange(N) if ctrl is None else make_perms(N)[ctrl]
    t_rec = np.arange(0.5, N / 4 + 1e-9, 0.5)
    iu = np.triu_indices(N, 1)
    M = quad_form_local(g, N, Kw, v7.H_LOC)
    dirs = kick_dirs(); R, dE = [], []
    for m in dirs:
        K = sum(m[a] * Kw[a] for a in range(4)); U = expm(-1j * THETA * K)
        p = v7.apply2(g, 0, 1, N, U=U.reshape(2, 2, 2, 2))
        dE.append(np.real(np.vdot(p, H @ p)) - E0)
        Is, _ = evolve(p, N, alpha, src, I0b, t_rec)
        R.append(np.concatenate([(I - I_gs)[iu] for I in Is]) / THETA ** 2)
    R = np.array(R); dE = np.array(dE) / THETA ** 2
    Q = np.zeros((R.shape[1], 4, 4))
    for a in range(4):
        Q[:, a, a] = R[a]
    k = 4
    for a in range(4):
        for b in range(a + 1, 4):
            Q[:, a, b] = Q[:, b, a] = R[k] - (R[a] + R[b]) / 2; k += 1
    pred = np.einsum("ka,pab,kb->kp", np.array(dirs[10:]), Q, np.array(dirs[10:]))
    nonlin = np.median(np.linalg.norm(R[10:] - pred, axis=1) / np.maximum(np.linalg.norm(R[10:], axis=1), 1e-15))
    dE_pred = np.einsum("ka,ab,kb->k", np.array(dirs), M, np.array(dirs))
    res = dict(N=N, alpha=alpha, ctrl=-1 if ctrl is None else ctrl, E0=E0, gap=gap, cov_min_eig=cmin,
               nonlin=float(nonlin), M_check=float(np.max(np.abs(dE - dE_pred)) / np.max(np.abs(dE))),
               runtime_s=time.time() - t0)
    return res, Q, M, {k: quad_form_local(g, N, Kw, O) for k, O in PLACEBO_OPS.items()}, t_rec, iu

# ---------------- analysis of forms ----------------
def traceless_basis(d=4):
    B = []
    for a in range(d):
        for b in range(a + 1, d):
            E = np.zeros((d, d)); E[a, b] = E[b, a] = 1 / np.sqrt(2); B.append(E)
    for k in range(1, d):              # diagonal traceless, orthonormal
        v = np.zeros(d); v[:k] = 1; v[k] = -k; v /= np.linalg.norm(v); B.append(np.diag(v))
    return np.array(B)                  # (9, 4, 4)

TB = traceless_basis()
def vec9(Mx):
    return np.einsum("kab,...ab->...k", TB, Mx)

PROBES = np.random.default_rng(7).normal(size=(4000, 9)); PROBES /= np.linalg.norm(PROBES, axis=1, keepdims=True)

def form_stats(Q, M, placebos):
    q = vec9(Q)                                         # (p, 9) traceless parts
    iso = np.trace(Q, axis1=1, axis2=2) / 2.0           # coefficient on the identity/2 (unit-norm identity)
    iso_frac = float(np.sum(iso ** 2) / (np.sum(iso ** 2) + np.sum(q ** 2)))
    tot = np.sum(q ** 2)
    def eta(u):
        u = u / np.linalg.norm(u); return float(np.sum((q @ u) ** 2) / tot)
    mE = vec9(M); eta_E = eta(mE)
    probes = np.sum((q @ PROBES.T) ** 2, 0) / tot
    out = dict(eta_E=eta_E, pct_E=float(np.mean(probes < eta_E)),
               eta_max=float(np.linalg.eigvalsh(q.T @ q).max() / tot), iso_frac=iso_frac,
               M_aniso=float(np.linalg.norm(mE) / np.linalg.norm(M)))
    for k, P in placebos.items():
        v = vec9(P); out[f"eta_{k}"] = eta(v) if np.linalg.norm(v) > 1e-12 else np.nan
    return out

def task_list(sizes, core=False):
    """core=True: only the configurations the decision rules use (alpha = 0, +/-0.5, and the controls)."""
    t = []
    for N in sizes:
        for a in ((0.0, -0.5, 0.5) if core else ALPHAS):
            t.append((N, a, None))
        for a in (-0.5, 0.5):
            for c in range(N_PERM):
                t.append((N, a, c))
    return t

def run_and_analyse(args):
    res, Q, M, plac, t_rec, iu = run_config(args)
    res.update(form_stats(Q, M, plac))
    # per-time eta_E (secondary)
    npair = len(iu[0])
    for i, t in enumerate(t_rec):
        res[f"eta_E_t{t:.1f}"] = form_stats(Q[i * npair:(i + 1) * npair], M, {})["eta_E"]
    return res

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", choices=["A", "BC"], required=True)
    ap.add_argument("--sizes", type=int, nargs="+", default=[10, 12, 14, 16])
    ap.add_argument("--procs", type=int, default=1)
    ap.add_argument("--out", default=None)
    ap.add_argument("--core", action="store_true")
    a = ap.parse_args()
    import pandas as pd
    if a.stage == "A":
        res = stage_A(tuple(a.sizes))
        json.dump(res, open(a.out or "v8_stageA.json", "w"), indent=1)
        print(pd.DataFrame(res["E0"]).to_string(index=False)); print(pd.DataFrame(res["c"]).to_string(index=False))
        print(pd.DataFrame(res["lightcone"])[["N", "v_front"]].to_string(index=False))
    else:
        tasks = task_list(a.sizes, core=a.core)
        if a.procs > 1:
            from multiprocessing import Pool
            with Pool(a.procs) as pool:
                rows = pool.map(run_and_analyse, tasks, chunksize=1)
        else:
            rows = [run_and_analyse(t) for t in tasks]
        df = pd.DataFrame(rows); df.to_csv(a.out or "v8_forms.csv", index=False)
        print(df[["N", "alpha", "ctrl", "eta_E", "pct_E", "eta_max", "iso_frac", "nonlin", "M_check", "runtime_s"]].round(4).to_string(index=False))
