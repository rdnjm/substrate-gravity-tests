"""
Substrate toy model v7 -- exact state vector, corrected kick-response measurement.

Same physical setup as v5: N qubits on a ring, transverse-field Ising two-qubit gate
U = exp(-i dt H_pair), H_pair = J Z Z + (h/2)(X I + I X), J = 1.0, h = 1.05, dt = 0.4,
STEPS = 10 evolution steps from a random product state, geometry from mutual information.

WHAT CHANGED RELATIVE TO v5 (and why)
 1. Response reference.  v5 measured  D(kicked, t+3) - D(unkicked, t).  That mixes the kick
    with 3 steps of ordinary evolution; with no kick at all the v5 statistic is just as
    negative (one-way -0.87, write-back -0.75 at N=10).  v7 measures
        dI = I(kicked, t+3) - I(reference, t+3)
    where the reference is the unkicked state evolved with the same pairing rule and the
    same random-number stream.  Anything nonzero is caused by the kick.
 2. Energy-matched and energy-free controls.  Three kicks per run, all local unitaries on
    qubit 0, qubit 1, or both:
        plus  : total TFIM energy change  dE = +0.01  (smallest-disturbance such kick)
        zero  : dE = 0, state disturbance (infidelity) matched to the plus kick
        minus : dE = -0.01, infidelity matched to the plus kick
    (+0.05 of *total* energy is unreachable by local rotations in most one-way runs.)
    If the geometry responds to *energy* rather than to *any local disturbance*,
    plus and zero must differ, and plus and minus must differ in sign.
 3. Energy is the change of the full ring Hamiltonian H = J sum ZZ + h sum X
    (only bonds (N-1,0), (0,1), (1,2) can change), not just <H_pair> on bond (0,1).
 4. Fixed information -> distance mapping.  D = -ln(I / 2 bits), floor 1e-4 (cap 9.21).
    v5 divided by the state's own max(I), so a kick that changed max(I) rescaled every
    distance at once.  Primary observables use I directly (mapping-free); D is used only
    for write-back pairing and for rank correlations restricted to uncapped pairs.
 5. Random-pairing control mode ("random"): identical code path and RNG consumption as
    write-back but beta = 0, i.e. partners chosen without reference to geometry.
    write-back minus random isolates the effect of geometry feedback; one-way vs
    write-back alone confounds feedback with non-local connectivity.
 6. Post-kick dynamics follows each mode's own rule (POST = "own"); POST = "fixed"
    reproduces v5/v6 behaviour (brickwork after the kick in every mode).
 7. Statistics per seed (the independent unit), mean +/- standard error over seeds,
    paired comparisons between modes (same seed -> same initial state).  v5 pooled
    points from all seeds into one correlation.
 8. The v5 statistic is still computed ("legacy") with and without the kick, so the
    artefact can be tracked across N.

PRE-REGISTERED READOUTS (fixed before running v7)
  A_k     : mean |dI(0,k)| and |dI(1,k)| over sites k not in {0,1}, for kick k
  E-spec  : A_plus - A_zero                (energy-specific response amplitude)
  odd     : mean (dI_plus - dI_minus)/2    (part of the response odd in energy)
  loc_r   : Spearman(|dI_plus|, ring distance from bond (0,1))   (negative = local)
  stab_I  : v5 stability formula applied to the mutual-information matrices
  Mode test (research plan, Phase 2): a write-back vs random gap that exceeds 2 SE and
  grows with N.  Energy test: E-spec and odd distinguishable from 0 at > 2 SE.

Run:   python substrate_toy_model_v7.py --sizes 10 12 14 16 18 --seeds 10 --procs 5
Test:  python substrate_toy_model_v7.py --selftest
Exact state vector: memory 16 * 2^N bytes per state (N=18: 4 MB, N=22: 64 MB).
Requires: numpy, scipy (matplotlib only for plotting elsewhere)
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
import argparse, json, time
import numpy as np
from scipy.linalg import expm
from scipy.stats import spearmanr

# ---------------- model parameters (unchanged from v5) ----------------
J, H_FIELD, DT = 1.0, 1.05, 0.4
STEPS = 10
RESP_STEPS = 3
BETA = 0.2
MAX_RANGE = None            # None = any partner (as v5); int = ring-distance cap (as v6)
I_MAX, I_FLOOR_FRAC = 2.0, 1e-4
# Total-energy kicks of +0.05 are unreachable by local unitaries on qubits 0/1 in most
# one-way runs (those states sit near a local energy maximum), so v7 uses +/-0.01.
# Runs where any kick misses its target by more than KICK_TOL are flagged (hit_* = False)
# and excluded from the energy tests.
KICK_TARGETS = {"plus": +0.01, "zero": 0.0, "minus": -0.01}
KICK_TOL = 0.003
MODES = ["one-way", "write-back", "random"]

X = np.array([[0, 1], [1, 0]], complex); Y = np.array([[0, -1j], [1j, 0]])
Z = np.diag([1, -1]).astype(complex); I2 = np.eye(2, dtype=complex)
H_PAIR = J * np.kron(Z, Z) + 0.5 * H_FIELD * (np.kron(X, I2) + np.kron(I2, X))
U_ISING = expm(-1j * DT * H_PAIR)
U4 = U_ISING.reshape(2, 2, 2, 2)

# ---------------- state-vector primitives ----------------
def apply1(psi, op, i, N):
    t = np.tensordot(op, psi.reshape([2] * N), axes=([1], [i]))
    return np.moveaxis(t, 0, i).reshape(-1)

def apply2(psi, i, j, N, U=U4):
    t = np.tensordot(U, psi.reshape([2] * N), axes=([2, 3], [i, j]))
    return np.moveaxis(t, [0, 1], [i, j]).reshape(-1)

def rdm(psi, sites, N):
    """Reduced density matrix; basis ordered as `sites`."""
    m = np.moveaxis(psi.reshape([2] * N), list(sites), list(range(len(sites))))
    m = m.reshape(2 ** len(sites), -1)
    return m @ m.conj().T

def vn_entropy(rho):
    p = np.linalg.eigvalsh((rho + rho.conj().T) / 2)
    p = p[p > 1e-12]
    return float(-np.sum(p * np.log2(p)))

def mutual_info(psi, N):
    S1 = [vn_entropy(rdm(psi, [i], N)) for i in range(N)]
    I = np.zeros((N, N))
    for i in range(N):
        for j in range(i + 1, N):
            I[i, j] = I[j, i] = max(S1[i] + S1[j] - vn_entropy(rdm(psi, [i, j], N)), 0.0)
    return I

def dist_fixed(I):
    D = -np.log(np.clip(I / I_MAX, I_FLOOR_FRAC, None)); np.fill_diagonal(D, 0); return D

def dist_legacy(I):
    """v5 mapping (normalised by the state's own max I)."""
    D = -np.log(np.clip(I / max(I.max(), 1e-12), 1e-4, None)); np.fill_diagonal(D, 0); return D

D_CAP = -np.log(I_FLOOR_FRAC)

# ---------------- pairing rules ----------------
def ring_dist(i, j, N):
    d = abs(i - j); return min(d, N - d)

def ring_pairs(N, step):
    return [(i, (i + 1) % N) for i in range(step % 2, N, 2)]

def soft_pairs(D, rng, beta, N, max_range=MAX_RANGE):
    """v5 write-back rule; beta = 0 gives geometry-blind random pairing with identical RNG use."""
    free, pairs = list(range(N)), []
    rng.shuffle(free)
    while len(free) > 1:
        i = free.pop(0)
        cands = [k for k in free if max_range is None or ring_dist(i, k, N) <= max_range]
        if not cands:
            continue
        w = np.exp(-beta * D[i, cands]); w /= w.sum()
        j = cands[int(rng.choice(len(cands), p=w))]
        free.remove(j); pairs.append((i, j))
    return pairs

def choose_pairs(mode, D, rng, step, N):
    if mode == "one-way" or D is None:
        return ring_pairs(N, step)
    return soft_pairs(D, rng, BETA if mode == "write-back" else 0.0, N)

# ---------------- evolution ----------------
def initial_state(N, rng):
    psi = np.zeros(2 ** N, complex); psi[0] = 1
    for q in range(N):          # same draws as v5 -> same initial state for a given seed
        th = rng.uniform(0, np.pi)
        psi = apply1(psi, np.array([[np.cos(th / 2), -np.sin(th / 2)],
                                    [np.sin(th / 2), np.cos(th / 2)]], complex), q, N)
    return psi

def evolve(N, mode, seed):
    rng = np.random.default_rng(seed)
    psi = initial_state(N, rng)
    D, I_hist, plog = None, [], []
    for s in range(STEPS):
        pairs = choose_pairs(mode, D, rng, s, N)
        for i, j in pairs:
            psi = apply2(psi, i, j, N)
        plog.append(frozenset(tuple(sorted(p)) for p in pairs))
        I = mutual_info(psi, N); I_hist.append(I); D = dist_fixed(I)
    return psi, I_hist, plog

def stability(hist):
    tail = hist[-3:]; avg = np.mean(tail, axis=0)
    return float(np.mean([np.abs(h - avg).mean() for h in tail]) / (np.abs(avg).mean() + 1e-12))

def repeat_rate(plog):
    return float(np.mean([plog[k] == plog[k - 1] for k in range(1, len(plog))]))

# ---------------- calibrated kicks ----------------
def _fib_axes(n):
    k = np.arange(n) + 0.5; phi = np.arccos(1 - 2 * k / n); th = np.pi * (1 + 5 ** 0.5) * k
    return np.stack([np.sin(phi) * np.cos(th), np.sin(phi) * np.sin(th), np.cos(phi)], 1)

def _build_candidates(n_axes=30, n_theta=90):
    axes = np.vstack([np.eye(3), _fib_axes(n_axes)])
    thetas = np.linspace(0, np.pi, n_theta + 1)[1:]          # exclude identity
    ops2, meta = [], []
    for a, n in enumerate(axes):
        G = n[0] * X + n[1] * Y + n[2] * Z
        for th in thetas:
            R = np.cos(th) * I2 - 1j * np.sin(th) * G
            for sites in ((0,), (1,), (0, 1)):
                R0 = R if 0 in sites else I2; R1 = R if 1 in sites else I2
                ops2.append(np.kron(R0, R1)); meta.append((a, th, sites, R))
    # embed on local sites ordered (N-1, 0, 1, 2): identity on N-1 and 2
    ops4 = np.array([np.kron(np.kron(I2, o), I2) for o in ops2])
    return ops4, meta

_CAND_OPS, _CAND_META = None, None
H_LOC = (np.kron(H_PAIR, np.eye(4)) + np.kron(np.kron(I2, H_PAIR), I2) + np.kron(np.eye(4), H_PAIR))
H_LOC01 = np.kron(np.kron(I2, H_PAIR), I2)

def kick_scan(psi, N):
    """Energy change of the full ring H and infidelity for every candidate local unitary,
    computed exactly from the 4-site RDM of sites (N-1, 0, 1, 2)."""
    global _CAND_OPS, _CAND_META
    if _CAND_OPS is None:
        _CAND_OPS, _CAND_META = _build_candidates()
    rho = rdm(psi, [N - 1, 0, 1, 2], N)
    U = _CAND_OPS
    B = U @ rho @ np.conj(np.transpose(U, (0, 2, 1)))
    E0 = np.real(np.trace(H_LOC @ rho)); E01_0 = np.real(np.trace(H_LOC01 @ rho))
    dE = np.real(np.einsum("ij,kji->k", H_LOC, B)) - E0
    dE01 = np.real(np.einsum("ij,kji->k", H_LOC01, B)) - E01_0
    infid = 1 - np.abs(np.einsum("ij,kji->k", rho, U)) ** 2
    return dE, dE01, infid

def select_kicks(psi, N):
    dE, dE01, infid = kick_scan(psi, N)
    out = {}
    ok = np.abs(dE - KICK_TARGETS["plus"]) < KICK_TOL
    if ok.any():
        idx = np.flatnonzero(ok)[np.argmin(infid[ok])]
    else:
        idx = int(np.argmin(np.abs(dE - KICK_TARGETS["plus"])))
    out["plus"] = (idx, bool(ok.any()))
    f_ref = infid[idx]
    for name in ("zero", "minus"):
        ok = np.abs(dE - KICK_TARGETS[name]) < KICK_TOL
        if ok.any():
            idx2 = np.flatnonzero(ok)[np.argmin(np.abs(infid[ok] - f_ref))]
        else:
            idx2 = int(np.argmin(np.abs(dE - KICK_TARGETS[name])))
        out[name] = (idx2, bool(ok.any()))
    kicks = {}
    for name, (idx, hit) in out.items():
        a, th, sites, R = _CAND_META[idx]
        p = psi
        for s in sites:
            p = apply1(p, R, s, N)
        kicks[name] = dict(psi=p, dE=float(dE[idx]), dE01=float(dE01[idx]),
                           infid=float(infid[idx]), hit=hit, sites=sites, theta=float(th))
    return kicks

# ---------------- response ----------------
def run_branch(psi, I_pre, N, mode, seed, post):
    rng = np.random.default_rng([seed, 7919])                  # common random numbers
    m = mode if post == "own" else "one-way"
    I = I_pre
    for s in range(RESP_STEPS):
        pairs = choose_pairs(m, dist_fixed(I), rng, STEPS + s, N)
        for i, j in pairs:
            psi = apply2(psi, i, j, N)
        if m != "one-way" or s == RESP_STEPS - 1:
            I = mutual_info(psi, N)
    return psi, I

def bond_dist(k, N):
    """Ring distance from site k to the source bond (0,1)."""
    return min(ring_dist(k, 0, N), ring_dist(k, 1, N))

def run_one(args):
    N, mode, seed, post = args
    t0 = time.time()
    psi, I_hist, plog = evolve(N, mode, seed)
    I_pre = I_hist[-1]; D_pre = dist_fixed(I_pre)
    kicks = select_kicks(psi, N)
    _, I_ref = run_branch(psi, I_pre, N, mode, seed, post)
    dI = {k: run_branch(v["psi"], I_pre, N, mode, seed, post)[1] - I_ref for k, v in kicks.items()}

    ks = [k for k in range(N) if k not in (0, 1)]
    r = np.array([bond_dist(k, N) for k in ks])
    def src(M):                                     # response seen from the source bond
        return 0.5 * (M[0, ks] + M[1, ks])
    iu = np.triu_indices(N, 1)
    row = dict(N=N, mode=mode, seed=seed, post=post,
               stab_I=stability(I_hist), repeat_rate=repeat_rate(plog),
               frac_capped=float(np.mean(I_pre[iu] / I_MAX < I_FLOOR_FRAC)),
               mean_I=float(I_pre[iu].mean()),
               e_density=float(sum(np.real(np.trace(rdm(psi, [i, (i + 1) % N], N) @ H_PAIR))
                                   for i in range(N)) / N))
    row["all_hit"] = all(v["hit"] for v in kicks.values())
    for k, v in kicks.items():
        a = np.abs(src(dI[k]))
        row.update({f"dE_{k}": v["dE"], f"dE01_{k}": v["dE01"], f"infid_{k}": v["infid"],
                    f"hit_{k}": v["hit"], f"A_{k}": float(a.mean()),
                    f"Aall_{k}": float(np.abs(dI[k][iu]).mean())})
        row[f"loc_r_{k}"] = float(spearmanr(a, r)[0]) if a.std() > 0 else np.nan
        D0 = 0.5 * (D_pre[0, ks] + D_pre[1, ks]); unc = D0 < D_CAP - 1e-9
        row[f"loc_D_{k}"] = float(spearmanr(a[unc], D0[unc])[0]) if unc.sum() >= 4 and a[unc].std() > 0 else np.nan
    odd = 0.5 * src(dI["plus"] - dI["minus"])
    row["Espec"] = row["A_plus"] - row["A_zero"]
    row["odd_signed"] = float(odd.mean()); row["odd_abs"] = float(np.abs(odd).mean())
    row["near_signed_plus"] = float(src(dI["plus"])[r == 1].mean())
    row["near_signed_minus"] = float(src(dI["minus"])[r == 1].mean())
    # legacy v5 statistic: corr(D_legacy(t)[0,2:], D_legacy(kicked,t+3) - D_legacy(t))
    Dl0 = dist_legacy(I_pre)
    for name, I_after in (("kick", I_ref + dI["plus"]), ("nokick", I_ref)):
        x, y = Dl0[0, 2:], (dist_legacy(I_after) - Dl0)[0, 2:]
        row[f"legacy_{name}"] = float(np.corrcoef(x, y)[0, 1])
    prof = [dict(N=N, mode=mode, seed=seed, post=post, kick=k, r=int(rr), dI=float(val))
            for k in dI for rr, val in zip(r, src(dI[k]))]
    row["runtime_s"] = time.time() - t0
    return row, prof

# ---------------- self tests ----------------
def selftest():
    res = {}
    # Bell pair MI = 2 bits; product state MI = 0
    N = 4; psi = np.zeros(16, complex); psi[0] = psi[0b1100] = 2 ** -0.5
    I = mutual_info(psi, N); res["bell_MI"] = I[0, 1]; res["bell_other_MI"] = I[0, 2]
    rng = np.random.default_rng(1); psi = initial_state(8, rng)
    res["product_MI_max"] = mutual_info(psi, 8).max()
    # local unitaries leave MI unchanged
    N = 10; psi, Ih, _ = evolve(N, "one-way", 3); kicks = select_kicks(psi, N)
    res["MI_change_under_kick"] = float(np.abs(mutual_info(kicks["plus"]["psi"], N) - Ih[-1]).max())
    # kick energy from 4-site RDM equals full-ring energy difference
    def Etot(p):
        return sum(np.real(np.trace(rdm(p, [i, (i + 1) % N], N) @ H_PAIR)) for i in range(N))
    res["kick_dE_err"] = max(abs((Etot(v["psi"]) - Etot(psi)) - v["dE"]) for v in kicks.values())
    res["kick_dE"] = {k: v["dE"] for k, v in kicks.items()}
    res["kick_infid"] = {k: v["infid"] for k, v in kicks.items()}
    # no-kick branch is exactly zero; one-way response vanishes outside the light cone
    I_pre = Ih[-1]
    _, Iref = run_branch(psi, I_pre, N, "one-way", 3, "own")
    _, Iref2 = run_branch(psi.copy(), I_pre, N, "one-way", 3, "own")
    res["nokick_max_dI"] = float(np.abs(Iref2 - Iref).max())
    _, Ik = run_branch(kicks["plus"]["psi"], I_pre, N, "one-way", 3, "own")
    cone = {0, 1}
    for s in range(RESP_STEPS):
        for i, j in ring_pairs(N, STEPS + s):
            if i in cone or j in cone:
                cone |= {i, j}
    out = [k for k in range(N) if k not in cone]
    res["lightcone_sites"] = sorted(cone)
    res["outside_cone_max_dI"] = float(max(abs(Ik[i, j] - Iref[i, j]) for i in out for j in out if i < j)) if len(out) > 1 else 0.0
    # random-mode branches see identical pairings (geometry-blind)
    r1 = np.random.default_rng([5, 7919]); r2 = np.random.default_rng([5, 7919])
    Da, Db = np.random.rand(N, N), np.random.rand(N, N)
    res["random_pairs_identical"] = soft_pairs(Da, r1, 0.0, N) == soft_pairs(Db, r2, 0.0, N)
    return res

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--sizes", type=int, nargs="+", default=[10, 12, 14, 16, 18])
    ap.add_argument("--seeds", type=int, default=10)
    ap.add_argument("--modes", nargs="+", default=MODES)
    ap.add_argument("--post", default="own", choices=["own", "fixed"])
    ap.add_argument("--procs", type=int, default=1)
    ap.add_argument("--out", default="v7_results")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        print(json.dumps(selftest(), indent=1, default=str)); raise SystemExit
    import pandas as pd
    tasks = [(N, m, s, a.post) for N in a.sizes for m in a.modes for s in range(a.seeds)]
    if a.procs > 1:
        from multiprocessing import Pool
        with Pool(a.procs) as pool:
            res = pool.map(run_one, tasks, chunksize=1)
    else:
        res = [run_one(t) for t in tasks]
    rows = pd.DataFrame([r for r, _ in res]); prof = pd.DataFrame([p for _, ps in res for p in ps])
    rows.to_csv(f"{a.out}_runs.csv", index=False); prof.to_csv(f"{a.out}_profiles.csv", index=False)
    print(rows.groupby(["N", "mode"])[["A_plus", "A_zero", "Espec", "odd_signed", "loc_r_plus",
                                       "stab_I", "legacy_kick", "legacy_nokick"]].mean().round(3))
