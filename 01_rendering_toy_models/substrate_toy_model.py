"""
Substrate toy model: emergent geometry from entanglement.
Compares one-way vs write-back rendering of a qubit "substrate".
Requires: numpy, matplotlib
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

N = 10          # qubits in the substrate
STEPS = 6       # evolution steps
SEEDS = 5       # repeat runs to check stability

def random_unitary(d, rng):
    z = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
    q, r = np.linalg.qr(z)
    return q * (np.diag(r) / abs(np.diag(r)))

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
    D = None
    history = []
    for s in range(STEPS):
        if mode == "write-back" and D is not None:
            pairs = nearest_pairs(D)
        else:
            pairs = ring_pairs(s)
        for i, j in pairs:
            psi = apply2(psi, random_unitary(4, rng), i, j)
        D = geometry(psi)
        history.append(D)
    return psi, history

def stability(history):
    """How much the geometry still changes in the last step (lower = more stable)."""
    a, b = history[-2], history[-1]
    return np.abs(b - a).mean() / (np.abs(b).mean() + 1e-12)

def energy_response(psi, D, rng):
    """Inject 'energy' at qubits 0,1 and measure distance change vs distance."""
    psi2 = apply2(psi, random_unitary(4, rng), 0, 1)
    D2 = geometry(psi2)
    return D[0, 2:], (D2 - D)[0, 2:]

if __name__ == "__main__":
    results = {}
    for mode in ["one-way", "write-back"]:
        stabs, xs, ys = [], [], []
        for seed in range(SEEDS):
            rng = np.random.default_rng(seed)
            psi, hist = evolve(mode, rng)
            stabs.append(stability(hist))
            x, y = energy_response(psi, hist[-1], rng)
            xs += list(x); ys += list(y)
        results[mode] = (np.mean(stabs), np.std(stabs), xs, ys, psi, hist[-1])
        print(f"{mode:10s} stability: {np.mean(stabs):.3f} +/- {np.std(stabs):.3f}")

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
    plt.savefig("substrate_toy_model.png", dpi=150)
    print("Saved plot to substrate_toy_model.png")
