# REVIEW NOTE (added 3 Dec 2026; code below unchanged).
# This script has the same mismatched-time bug as substrate_toy_model_v5.py (README Corrections item 1):
# energy_response evolves the kicked and unkicked states for 3 steps but returns D(kicked, t+3) - D(before),
# using the stale pre-evolution distance matrix. The locality correlation it prints therefore measures ordinary
# evolution and appears with no kick at all (review of 3 Dec 2026: no-kick statistic -0.87 one-way / -0.75
# write-back, 5 seeds x 8 distances, provisional). Its locality numbers and scatter panels are uninterpretable.
# Kept unchanged as part of the record. See ../README.md, Corrections item 1, and NOTE_v5.md.
"""
Substrate toy model v5 (equal +0.05 injection, kick may use qubit 0, 1, or both):
Based on v3: transverse-field Ising dynamics instead of random unitaries.
H = sum J Z_i Z_j + h sum X_i on the active pairs; energy is now a real expectation value.: emergent geometry from entanglement.
Compares one-way vs write-back rendering of a qubit "substrate".
Requires: numpy, matplotlib
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

N = 14          # qubits in the substrate
STEPS = 10       # evolution steps
SEEDS = 2       # repeat runs to check stability

def random_unitary(d, rng):
    z = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
    q, r = np.linalg.qr(z)
    return q * (np.diag(r) / abs(np.diag(r)))

from scipy.linalg import expm
J, H_FIELD, DT = 1.0, 1.05, 0.4
X = np.array([[0, 1], [1, 0]], complex); Z = np.diag([1, -1]).astype(complex); I2 = np.eye(2)
H_PAIR = J * np.kron(Z, Z) + 0.5 * H_FIELD * (np.kron(X, I2) + np.kron(I2, X))
U_ISING = expm(-1j * DT * H_PAIR)

def ising_unitary(rng=None):
    return U_ISING

def apply1(psi, op, i):
    t = np.tensordot(op, psi.reshape([2] * N), axes=([1], [i]))
    return np.moveaxis(t, 0, i).reshape(-1)

def local_energy(psi, i, j):
    """<H_pair> on qubits i,j: a physically meaningful energy."""
    phi = apply2(psi, H_PAIR, i, j)
    return float(np.real(np.vdot(psi, phi)))

def apply2(psi, U, i, j):
    t = psi.reshape([2] * N)
    t = np.tensordot(U.reshape(2, 2, 2, 2), t, axes=([2, 3], [i, j]))
    t = np.moveaxis(t, [0, 1], [i, j])
    return t.reshape(-1)

def entropy(psi, keep):
    others = [k for k in range(N) if k not in keep]
    m = np.transpose(psi.reshape([2] * N), keep + others).reshape(2 ** len(keep), -1)
    p = np.linalg.eigvalsh(m @ m.conj().T)
    p = p[p > 1e-12]
    return -np.sum(p * np.log2(p))

def geometry(psi):
    """Render: mutual information -> distance."""
    S1 = [entropy(psi, [i]) for i in range(N)]
    I = np.zeros((N, N))
    for i in range(N):
        for j in range(i + 1, N):
            I[i, j] = I[j, i] = max(S1[i] + S1[j] - entropy(psi, [i, j]), 0)
    D = -np.log(np.clip(I / max(I.max(), 1e-12), 1e-4, None))
    np.fill_diagonal(D, 0)
    return D

def embed(D, dim=2):
    J = np.eye(N) - 1 / N
    B = -0.5 * J @ (D ** 2) @ J
    w, v = np.linalg.eigh(B)
    idx = np.argsort(w)[::-1][:dim]
    return v[:, idx] * np.sqrt(np.maximum(w[idx], 0))

def ring_pairs(step):
    return [(i, (i + 1) % N) for i in range(step % 2, N, 2)]

def soft_pairs(D, rng, beta=0.2):
    """Write-back v2: pick partners with probability ~ exp(-beta*distance)."""
    free, pairs = list(range(N)), []
    rng.shuffle(free)
    while len(free) > 1:
        i = free.pop(0)
        w = np.exp(-beta * D[i, free]); w /= w.sum()
        j = free.pop(int(rng.choice(len(free), p=w)))
        pairs.append((i, j))
    return pairs

def nearest_pairs(D):
    """Write-back: pair each qubit with its closest free neighbour."""
    free, pairs = set(range(N)), []
    for i in np.argsort(D.sum(1)):
        if i not in free:
            continue
        cands = [j for j in free if j != i]
        if not cands:
            break
        j = min(cands, key=lambda k: D[i, k])
        pairs.append((int(i), int(j))); free -= {i, j}
    return pairs

def evolve(mode, rng):
    psi = np.zeros(2 ** N, dtype=complex); psi[0] = 1
    for q in range(N):  # random product state so seeds differ
        th = rng.uniform(0, np.pi)
        psi = apply1(psi, np.array([[np.cos(th/2), -np.sin(th/2)], [np.sin(th/2), np.cos(th/2)]], complex), q)
    D = None
    history, pair_log = [], []
    for s in range(STEPS):
        if mode == "write-back" and D is not None:
            pairs = soft_pairs(D, rng)
        else:
            pairs = ring_pairs(s)
        for i, j in pairs:
            psi = apply2(psi, ising_unitary(), i, j)
        pair_log.append(frozenset(tuple(sorted(p)) for p in pairs))
        D = geometry(psi)
        history.append(D)
    return psi, history, pair_log

def repeat_rate(pair_log):
    """Fraction of steps that reuse exactly the previous step's pairs."""
    r = [pair_log[k] == pair_log[k - 1] for k in range(1, len(pair_log))]
    return float(np.mean(r))

def stability(history):
    """How much the geometry still changes in the last step (lower = more stable)."""
    tail = history[-3:]
    avg = np.mean(tail, axis=0)
    return np.mean([np.abs(h - avg).mean() for h in tail]) / (np.abs(avg).mean() + 1e-12)

def energy_response(psi, D, rng):
    """Inject 'energy' at qubits 0,1 and measure distance change vs distance."""
    # Calibrated kick: search local rotations on qubit 0 for one injecting exactly +TARGET energy
    TARGET = 0.05
    Y = np.array([[0, -1j], [1j, 0]]); E0 = local_energy(psi, 0, 1)
    best, err = None, 1e9
    for G in (X, Y, Z):
        for th in np.linspace(0, np.pi, 31):
            R = np.cos(th) * I2 - 1j * np.sin(th) * G
            for cand in (apply1(psi, R, 0), apply1(psi, R, 1), apply1(apply1(psi, R, 0), R, 1)):
                e = abs(local_energy(cand, 0, 1) - E0 - TARGET)
                if e < err:
                    best, err = cand, e
    psi2 = best
    print(f"   injected energy at (0,1): {local_energy(psi2,0,1)-E0:+.3f}")
    for _ in range(3):                         # let it propagate under Ising dynamics
        for i, j in ring_pairs(_):
            psi2 = apply2(psi2, U_ISING, i, j)
            psi = apply2(psi, U_ISING, i, j)
    D2 = geometry(psi2)
    return D[0, 2:], (D2 - D)[0, 2:]

if __name__ == "__main__":
    results = {}
    for mode in ["one-way", "write-back"]:
        stabs, xs, ys, reps = [], [], [], []
        for seed in range(SEEDS):
            rng = np.random.default_rng(seed)
            psi, hist, plog = evolve(mode, rng)
            stabs.append(stability(hist)); reps.append(repeat_rate(plog))
            x, y = energy_response(psi, hist[-1], rng)
            xs += list(x); ys += list(y)
        results[mode] = (np.mean(stabs), np.std(stabs), xs, ys, psi, hist[-1])
        print(f"   corr(distance, change): {np.corrcoef(xs, ys)[0,1]:+.2f}")
        print(f"{mode:10s} stability: {np.mean(stabs):.3f} +/- {np.std(stabs):.3f}   pair repeat rate: {np.mean(reps):.2f}")

    fig, ax = plt.subplots(2, 2, figsize=(10, 9))
    for k, mode in enumerate(results):
        _, _, xs, ys, psi, D = results[mode]
        P = embed(D)
        ax[0, k].scatter(P[:, 0], P[:, 1], s=80)
        for i, (px, py) in enumerate(P):
            ax[0, k].annotate(str(i), (px, py), xytext=(4, 4), textcoords="offset points")
        ax[0, k].set_title(f"Emergent geometry ({mode})")
        ax[1, k].scatter(xs, ys, alpha=0.6)
        ax[1, k].axhline(0, color="grey", lw=0.8)
        ax[1, k].set_xlabel("original distance from energy site")
        ax[1, k].set_ylabel("change in distance")
        ax[1, k].set_title(f"Response to injected energy ({mode})")
    plt.tight_layout()
    plt.savefig("scale_14.png", dpi=150)
    print("Saved plot to scale_14.png")
