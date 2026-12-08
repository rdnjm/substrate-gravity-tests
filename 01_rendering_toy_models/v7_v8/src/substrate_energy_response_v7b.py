"""
v7b: does the geometry response track the injected energy?  (Run 1 of the post-v7 plan.)

Uses the v7 model unchanged (substrate_toy_model_v7.py): same states, modes, pairing rules,
3 response steps, common random numbers across kicked branches.

KICK SPACE.  Kicks are U = exp(-i theta K) on qubits (0,1), K = sum_a n_a G_a with the six
generators G = {X0, Y0, Z0, X1, Y1, Z1}.  Directions are parametrised in whitened coordinates
m = C^{1/2} n, where C_ab is the (symmetrised) covariance of the G_a in the pre-kick state, so
every unit vector m gives the same disturbance (infidelity ~ theta^2 = F_STAR = 1e-3, which is
the size of the v7 kicks).  Equal-disturbance kicks = the unit 6-sphere in m.

LINEAR RESPONSE.  For small theta,  dE ~ theta g.m  and  dI_p ~ theta L_p.m  for every qubit
pair p.  L (pairs x 6) is measured by central differences along +/- e_a; 30 random directions
(fixed set, same for all states) test the linear prediction; +/- g_hat are run directly.

PRE-REGISTERED READOUTS (fixed before running)
  eta_E   = |L g_hat|^2 / |L|_F^2 : fraction of the response (over equal-disturbance kicks)
            carried by the energy direction.  1 = response is a function of dE only;
            1/6 = expectation if the energy direction is unrelated to the response.
  pct_E   = percentile of eta_E among 4000 random unit directions u (null: uniform, mean 0.5).
  placebo : same percentile with g replaced by the gradient of a non-energy local observable
            (X, Y, Z on qubits 0 and 1; Z on 2; Z on N-1).
  R2_dir  : pooled through-origin R^2 of dI_p on dE across the 32 directly simulated kicks.
  src     : the same readouts restricted to pairs (0,k), (1,k), k not in {0,1}.
  posctrl : cos^2 between the energy direction g and the gradient of the *final* total ring
            energy after the 3 response steps.  In one-way mode (near energy-conserving
            brickwork) this must be close to 1 if the method can detect energy tracking.
  nonlin  : median |dI_direct - theta L m| / |dI_direct| over the 30 random directions.
DECISION RULES
  energy coupling : mean pct_E over seeds > 0.5 + 2 SE, and above the placebo median.
  mode effect     : write-back - random paired difference in pct_E > 2 SE and growing with N.
  validity        : nonlin < 0.1; posctrl(one-way) high.

Run: python substrate_energy_response_v7b.py --sizes 12 14 16 18 --seeds 20 --procs 5
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import argparse, sys, time
sys.path.append(os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.linalg import expm, eigh
from scipy.stats import spearmanr
import substrate_toy_model_v7 as v7

F_STAR = 1e-3
THETA = np.sqrt(F_STAR)
X, Y, Z, I2 = v7.X, v7.Y, v7.Z, v7.I2
GENS = [np.kron(P, I2) for P in (X, Y, Z)] + [np.kron(I2, P) for P in (X, Y, Z)]
def _unit(a): return a / np.linalg.norm(a, axis=1, keepdims=True)
RAND_DIRS = _unit(np.random.default_rng(2026).normal(size=(30, 6)))
U_PROBES = _unit(np.random.default_rng(7).normal(size=(4000, 6)))

def emb4(op2):                       # 2-site op on (0,1) -> local sites (N-1, 0, 1, 2)
    return np.kron(np.kron(I2, op2), I2)

def op4(P, pos):                     # single-site Pauli at local position 0..3
    ops = [I2] * 4; ops[pos] = P
    out = ops[0]
    for o in ops[1:]:
        out = np.kron(out, o)
    return out

PLACEBOS = {"X0": op4(X, 1), "Y0": op4(Y, 1), "Z0": op4(Z, 1), "X1": op4(X, 2), "Y1": op4(Y, 2),
            "Z1": op4(Z, 2), "Z2": op4(Z, 3), "Z_N-1": op4(Z, 0)}

def whitening(rho01):
    ev = np.array([np.real(np.trace(rho01 @ G)) for G in GENS])
    C = np.array([[np.real(np.trace(rho01 @ (Ga @ Gb + Gb @ Ga))) / 2 for Gb in GENS] for Ga in GENS])
    C -= np.outer(ev, ev)
    w, V = eigh(C)
    keep = w > 1e-8
    W = (V[:, keep] / np.sqrt(w[keep])) @ V[:, keep].T     # C^{-1/2} on its range
    return W, float(w.min()), int(keep.sum())

def gradient(rho4, W, O):
    """d<O>/dtheta at theta=0 for each whitened basis direction: i<[K_a, O]>."""
    g = []
    for a in range(6):
        K = emb4(sum(W[b, a] * GENS[b] for b in range(6)))
        g.append(np.real(1j * np.trace(rho4 @ (K @ O - O @ K))))
    return np.array(g)

def e_total(psi, N):
    return sum(np.real(np.trace(v7.rdm(psi, [i, (i + 1) % N], N) @ v7.H_PAIR)) for i in range(N))

def eta(L, u):
    return float(np.sum((L @ u) ** 2) / np.sum(L ** 2))

def pct(L, u):
    e = eta(L, u); probes = np.sum((L @ U_PROBES.T) ** 2, 0) / np.sum(L ** 2)
    return float(np.mean(probes < e)), e, float(np.linalg.eigvalsh(L.T @ L).max() / np.sum(L ** 2))

def run_state(args):
    N, mode, seed = args
    t0 = time.time()
    psi, I_hist, _ = v7.evolve(N, mode, seed)
    I_pre = I_hist[-1]
    rho01 = v7.rdm(psi, [0, 1], N); rho4 = v7.rdm(psi, [N - 1, 0, 1, 2], N)
    W, cmin, rank = whitening(rho01)
    g = gradient(rho4, W, v7.H_LOC); g_hat = g / np.linalg.norm(g)
    E0_loc = np.real(np.trace(v7.H_LOC @ rho4))
    dirs = [s * np.eye(6)[a] for a in range(6) for s in (+1, -1)] + list(RAND_DIRS) + [g_hat, -g_hat]
    psi_ref, I_ref = v7.run_branch(psi, I_pre, N, mode, seed, "own")
    Ef_ref = e_total(psi_ref, N)
    iu = np.triu_indices(N, 1)
    src = np.array([(i in (0, 1)) != (j in (0, 1)) for i, j in zip(*iu)])
    dI, dE0, dEf, infid = [], [], [], []
    for m in dirs:
        K = sum((W @ m)[b] * GENS[b] for b in range(6))
        U2 = expm(-1j * THETA * K)
        U4 = emb4(U2)
        dE0.append(np.real(np.trace(v7.H_LOC @ U4 @ rho4 @ U4.conj().T)) - E0_loc)
        infid.append(1 - abs(np.trace(rho01 @ U2)) ** 2)
        p = v7.apply2(psi, 0, 1, N, U=U2.reshape(2, 2, 2, 2))
        p, I = v7.run_branch(p, I_pre, N, mode, seed, "own")
        dI.append((I - I_ref)[iu]); dEf.append(e_total(p, N) - Ef_ref)
    dI, dE0, dEf = np.array(dI), np.array(dE0), np.array(dEf)
    L = np.stack([(dI[2 * a] - dI[2 * a + 1]) / (2 * THETA) for a in range(6)], 1)          # pairs x 6
    LEf = np.array([(dEf[2 * a] - dEf[2 * a + 1]) / (2 * THETA) for a in range(6)])
    quad = np.stack([(dI[2 * a] + dI[2 * a + 1]) / 2 for a in range(6)], 1)
    rd = slice(12, 42)
    pred = THETA * (L @ RAND_DIRS.T).T
    nonlin = np.median(np.linalg.norm(dI[rd] - pred, axis=1) / np.maximum(np.linalg.norm(dI[rd], axis=1), 1e-15))
    row = dict(N=N, mode=mode, seed=seed, cov_min_eig=cmin, rank=rank,
               dE_max=float(THETA * np.linalg.norm(g)), infid_mean=float(np.mean(infid)),
               infid_sd=float(np.std(infid)), nonlin=float(nonlin),
               quad_over_lin=float(np.linalg.norm(quad) / (THETA * np.linalg.norm(L))),
               resp_norm=float(THETA * np.linalg.norm(L) / np.sqrt(6)),
               posctrl_cos2=float((LEf @ g) ** 2 / (LEf @ LEf * (g @ g))))
    for tag, Lx, mask in (("", L, slice(None)), ("_src", L[src], src)):
        p_, e_, emax = pct(Lx, g_hat)
        row.update({f"pct_E{tag}": p_, f"eta_E{tag}": e_, f"eta_max{tag}": emax})
        plac = []
        for name, O in PLACEBOS.items():
            gp = gradient(rho4, W, O)
            plac.append(pct(Lx, gp / np.linalg.norm(gp))[0] if np.linalg.norm(gp) > 1e-12 else np.nan)
            row[f"pct_{name}{tag}"] = plac[-1]
        row[f"pct_placebo_median{tag}"] = float(np.nanmedian(plac))
        sel = slice(12, 44)
        x, Yd = dE0[sel], dI[sel][:, mask]
        row[f"R2_dir{tag}"] = float(np.sum((x @ Yd) ** 2) / (x @ x) / np.sum(Yd ** 2))
        row[f"spearman_abs{tag}"] = float(spearmanr(np.abs(x), np.abs(Yd).mean(1))[0])
    row["runtime_s"] = time.time() - t0
    return row

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--sizes", type=int, nargs="+", default=[12, 14, 16, 18])
    ap.add_argument("--seeds", type=int, default=20)
    ap.add_argument("--seed-start", type=int, default=0)
    ap.add_argument("--modes", nargs="+", default=v7.MODES)
    ap.add_argument("--procs", type=int, default=1)
    ap.add_argument("--out", default="v7b_energy_response.csv")
    a = ap.parse_args()
    import pandas as pd
    tasks = [(N, m, s) for N in a.sizes for m in a.modes for s in range(a.seed_start, a.seed_start + a.seeds)]
    if a.procs > 1:
        from multiprocessing import Pool
        with Pool(a.procs) as pool:
            rows = pool.map(run_state, tasks, chunksize=1)
    else:
        rows = [run_state(t) for t in tasks]
    df = pd.DataFrame(rows); df.to_csv(a.out, index=False)
    print(df.groupby(["N", "mode"])[["pct_E", "pct_placebo_median", "eta_E", "R2_dir", "posctrl_cos2", "nonlin"]].mean().round(3))
