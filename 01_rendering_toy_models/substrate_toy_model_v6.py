"""
Substrate toy model v6: tensor-network (MPS) version using quimb.
Same experiment as v5 (Ising dynamics, one-way vs write-back, equal +0.05 energy kick),
but scales to ~30-50 qubits. Write-back partners are limited to MAX_RANGE sites apart.

Install:  pip install quimb numpy scipy matplotlib
Run:      python substrate_toy_model_v6.py
Tune:     SIZES, SEEDS, MAX_BOND (higher = more accurate, slower)
"""
import numpy as np
import quimb.tensor as qtn
from scipy.linalg import expm

SIZES = [10, 18, 26, 34]
STEPS = 10
SEEDS = 4
MAX_BOND = 64        # bond dimension cap (accuracy vs speed)
MAX_RANGE = 4        # write-back may only pair qubits up to this far apart
BETA = 0.2
TARGET = 0.05

J, H_FIELD, DT = 1.0, 1.05, 0.4
X = np.array([[0, 1], [1, 0]], complex); Y = np.array([[0, -1j], [1j, 0]])
Z = np.diag([1, -1]).astype(complex); I2 = np.eye(2)
H_PAIR = J * np.kron(Z, Z) + 0.5 * H_FIELD * (np.kron(X, I2) + np.kron(I2, X))
U_ISING = expm(-1j * DT * H_PAIR)

def init_state(N, rng):
    arrays = []
    for _ in range(N):
        th = rng.uniform(0, np.pi)
        arrays.append(np.array([np.cos(th / 2), np.sin(th / 2)], complex))
    return qtn.MPS_product_state(arrays)

def gate2(mps, U, i, j):
    mps.gate_(U, (i, j), contract="swap+split", max_bond=MAX_BOND, cutoff=1e-10)

def gate1(mps, U, i):
    mps.gate_(U, i, contract=True)

def rdm(mps, sites):
    """Reduced density matrix of the given sites."""
    ket = mps.copy()
    bra = mps.H
    bra.mangle_inner_()
    for s in sites:
        bra.reindex_({mps.site_ind(s): f"b{s}"})
    out = [mps.site_ind(s) for s in sites] + [f"b{s}" for s in sites]
    rho = (ket & bra).contract(all, output_inds=out).data
    d = 2 ** len(sites)
    rho = rho.reshape(d, d)
    return rho / np.trace(rho)

def S(rho):
    p = np.linalg.eigvalsh((rho + rho.conj().T) / 2)
    p = p[p > 1e-12]
    return float(-np.sum(p * np.log2(p)))

def geometry(mps):
    N = mps.L
    S1 = [S(rdm(mps, [i])) for i in range(N)]
    I = np.zeros((N, N))
    for i in range(N):
        for j in range(i + 1, N):
            I[i, j] = I[j, i] = max(S1[i] + S1[j] - S(rdm(mps, [i, j])), 0)
    D = -np.log(np.clip(I / max(I.max(), 1e-12), 1e-4, None))
    np.fill_diagonal(D, 0)
    return D

def energy(mps, i, j):
    return float(np.real(np.trace(rdm(mps, [i, j]) @ H_PAIR)))

def ring_pairs(N, step):
    return [(i, i + 1) for i in range(step % 2, N - 1, 2)]   # open chain

def soft_pairs(D, rng):
    N = len(D)
    free = list(rng.permutation(N)); pairs = []
    while len(free) > 1:
        i = free.pop(0)
        cands = [k for k in free if abs(k - i) <= MAX_RANGE]
        if not cands:
            continue
        w = np.exp(-BETA * D[i, cands]); w /= w.sum()
        j = cands[int(rng.choice(len(cands), p=w))]
        free.remove(j); pairs.append((min(i, j), max(i, j)))
    return pairs

def evolve(N, mode, rng):
    mps = init_state(N, rng); D = None; hist = []; log = []
    for s in range(STEPS):
        pairs = soft_pairs(D, rng) if (mode == "write-back" and D is not None) else ring_pairs(N, s)
        for i, j in pairs:
            gate2(mps, U_ISING, i, j)
        log.append(frozenset(pairs))
        D = geometry(mps); hist.append(D)
    return mps, hist, log

def stability(hist):
    tail = hist[-3:]; avg = np.mean(tail, axis=0)
    return np.mean([np.abs(h - avg).mean() for h in tail]) / (np.abs(avg).mean() + 1e-12)

def kick_response(mps, D):
    E0 = energy(mps, 0, 1); best, err = None, 1e9
    for G in (X, Y, Z):
        for th in np.linspace(0, np.pi, 61):
            R = np.cos(th) * I2 - 1j * np.sin(th) * G
            for sites in ([0], [1], [0, 1]):
                c = mps.copy()
                for s in sites:
                    gate1(c, R, s)
                e = abs(energy(c, 0, 1) - E0 - TARGET)
                if e < err:
                    best, err = c, e
    ref = mps.copy(); kicked = best
    for step in range(3):
        for i, j in ring_pairs(mps.L, step):
            gate2(ref, U_ISING, i, j); gate2(kicked, U_ISING, i, j)
    D0, D1 = geometry(ref), geometry(kicked)
    return D0[0, 2:], (D1 - D0)[0, 2:], energy(best, 0, 1) - E0

if __name__ == "__main__":
    print(f"{'N':>4} {'mode':>11} {'stability':>14} {'locality corr':>14} {'kick':>7}")
    for N in SIZES:
        for mode in ["one-way", "write-back"]:
            stabs, xs, ys, kicks = [], [], [], []
            for seed in range(SEEDS):
                rng = np.random.default_rng(seed)
                mps, hist, log = evolve(N, mode, rng)
                stabs.append(stability(hist))
                x, y, k = kick_response(mps, hist[-1])
                xs += list(x); ys += list(y); kicks.append(k)
            c = np.corrcoef(xs, ys)[0, 1]
            print(f"{N:>4} {mode:>11} {np.mean(stabs):.3f}+/-{np.std(stabs):.3f} {c:>+14.2f} {np.mean(kicks):>+7.3f}", flush=True)
