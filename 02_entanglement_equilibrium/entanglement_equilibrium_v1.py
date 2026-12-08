"""
Entanglement-equilibrium test (mechanism #4).
Does the entanglement first law dS = d<K> hold with a LOCAL, geometric modular Hamiltonian?
That is the condition from which Jacobson-style arguments derive Einstein's equations;
any mismatch is where a correction term eps*C[rho] would live.

Model: critical transverse-field Ising chain, solved exactly as free fermions.
See prereg_entanglement_equilibrium.md for the decision rules (written before running).
Requires: numpy, scipy, matplotlib
"""
import numpy as np
from scipy.linalg import expm, eigh
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

J, H0 = 1.0, 1.0
V = 2.0          # light-cone velocity at J = h = 1
NU_CLIP = 1 - 1e-13

# ---------------- free-fermion machinery ----------------
def bdg(N, J=J, h=None):
    """H = (i/4) a^T A a for H = -J sum Z_j Z_{j+1} - sum_j h_j X_j (open chain)."""
    h = np.full(N, H0) if h is None else np.asarray(h, float)
    A = np.zeros((2 * N, 2 * N))
    for j in range(N):                      # X_j = i a_{2j} a_{2j+1}
        A[2 * j, 2 * j + 1] += -2 * h[j]; A[2 * j + 1, 2 * j] -= -2 * h[j]
    for j in range(N - 1):                  # Z_j Z_{j+1} = i a_{2j+1} a_{2j+2}
        A[2 * j + 1, 2 * j + 2] += -2 * J; A[2 * j + 2, 2 * j + 1] -= -2 * J
    return A

def energy(A, G):
    return -0.25 * np.sum(A * G)            # <H> with <a_m a_n> = delta + i G_mn

def ground(A):
    w, U = eigh(1j * A)
    S = (U * np.sign(w)) @ U.conj().T       # sign(iA)
    G = np.real(-1j * S)
    G2 = -G
    return G if energy(A, G) < energy(A, G2) else G2

def sub(G, sites):
    idx = np.ravel([[2 * s, 2 * s + 1] for s in sites])
    return G[np.ix_(idx, idx)]

def entropy(GA):
    nu = np.linalg.eigvalsh(1j * GA)
    nu = np.clip(nu[nu > 0], 0, NU_CLIP)
    p = (1 + nu) / 2
    return float(-np.sum(p * np.log(p) + (1 - p) * np.log(1 - p)))

def modular(GA):
    """K = (i/4) a^T W a with rho_A = exp(-K)/Z;  i*GA = tanh(i*W/2)."""
    w, U = eigh(1j * GA)
    w = np.clip(w, -NU_CLIP, NU_CLIP)
    return np.real(-2j * (U * np.arctanh(w)) @ U.conj().T)

def expect_K(W, GA):
    return -0.25 * np.sum(W * GA)

def geo_W(l, J=J, h=H0):
    """geometric (Bisognano-Wichmann / CFT) modular Hamiltonian on l sites."""
    beta = lambda x: (x + 0.5) * (l - 0.5 - x) / l
    W = np.zeros((2 * l, 2 * l))
    for j in range(l):
        c = (2 * np.pi / V) * beta(j) * (-2 * h)
        W[2 * j, 2 * j + 1] += c; W[2 * j + 1, 2 * j] -= c
    for j in range(l - 1):
        c = (2 * np.pi / V) * beta(j + 0.5) * (-2 * J)
        W[2 * j + 1, 2 * j + 2] += c; W[2 * j + 2, 2 * j + 1] -= c
    return W

def givens(n2, m, n, theta):
    R = np.eye(n2); c, s = np.cos(theta), np.sin(theta)
    R[m, m] = c; R[n, n] = c; R[m, n] = -s; R[n, m] = s
    return R

# ---------------- B1: check against exact spin diagonalization ----------------
def spin_check():
    N, sites = 8, [2, 3, 4]
    X = np.array([[0, 1], [1, 0]]); Z = np.diag([1., -1.]); I = np.eye(2)
    def op(o, j):
        out = np.array([[1.]])
        for k in range(N):
            out = np.kron(out, o if k == j else I)
        return out
    def Hspin(h):
        H = sum(-J * op(Z, j) @ op(Z, j + 1) for j in range(N - 1))
        return H + sum(-h * op(X, j) for j in range(N))
    def rdm(psi):
        t = psi.reshape([2] * N)
        rest = [k for k in range(N) if k not in sites]
        t = np.transpose(t, sites + rest).reshape(2 ** len(sites), -1)
        return t @ t.conj().T
    def vn(r):
        p = np.linalg.eigvalsh(r); p = p[p > 1e-14]; return -np.sum(p * np.log(p))
    from scipy.linalg import logm
    psi0 = np.linalg.eigh(Hspin(1.0))[1][:, 0]; psi1 = np.linalg.eigh(Hspin(1.05))[1][:, 0]
    r0, r1 = rdm(psi0), rdm(psi1)
    S_ed = vn(r0); rel_ed = np.real(np.trace(r1 @ (logm(r1) - logm(r0))))
    G0 = ground(bdg(N, h=np.full(N, 1.0))); G1 = ground(bdg(N, h=np.full(N, 1.05)))
    A0, A1 = sub(G0, sites), sub(G1, sites)
    S_ff = entropy(A0)
    rel_ff = expect_K(modular(A0), A1) - expect_K(modular(A0), A0) - (entropy(A1) - entropy(A0))
    return S_ed, S_ff, rel_ed, rel_ff

if __name__ == "__main__":
    out = {}
    # ---- B1
    S_ed, S_ff, rel_ed, rel_ff = spin_check()
    print(f"B1 entropy  ED {S_ed:.12f}  free-fermion {S_ff:.12f}  diff {abs(S_ed-S_ff):.1e}")
    print(f"B1 rel.ent. ED {rel_ed:.12f}  free-fermion {rel_ff:.12f}  diff {abs(rel_ed-rel_ff):.1e}")
    B1 = abs(S_ed - S_ff) < 1e-9 and abs(rel_ed - rel_ff) < 1e-9

    N = 400; A = bdg(N); G = ground(A)
    exactE = -0.25 * np.sum(np.abs(np.linalg.eigvalsh(1j * A)))
    print(f"   ground energy check: {energy(A, G):.10f} vs {exactE:.10f}")
    mid = N // 2

    # ---- B2
    ls = np.arange(8, 65, 4)
    Sl = [entropy(sub(G, range(mid - l // 2, mid - l // 2 + l))) for l in ls]
    c = 3 * np.polyfit(np.log(ls), Sl, 1)[0]
    print(f"B2 central charge c = {c:.4f}  (target 0.5)")
    B2 = abs(c - 0.5) < 0.02

    # ---- T1 locality of the exact modular Hamiltonian
    t1 = []
    for l in [8, 16, 32, 64]:
        sites = range(mid - l // 2, mid - l // 2 + l)
        W = modular(sub(G, sites)); Wg = geo_W(l)
        nn = np.zeros_like(W, bool)
        for m in range(2 * l - 1):
            nn[m, m + 1] = nn[m + 1, m] = True
        share = np.sum(W[nn] ** 2) / np.sum(W ** 2)
        err = np.linalg.norm(W[nn] - Wg[nn]) / np.linalg.norm(Wg[nn])
        t1.append((l, share, err, W, Wg))
        print(f"T1 l={l:3d}: nearest-neighbour share {share:.4f}   profile error vs geometric {err:.4f}")

    # ---- B3 + T2: local kick outside the interval, excitation travels in
    def kick_run(l, eps, tmax=None, steps=60):
        sites = list(range(mid - l // 2, mid - l // 2 + l))
        x0 = sites[0] - 12
        Gk = givens(2 * N, 2 * x0, 2 * x0 + 1, 0.0)  # placeholder identity
        # kick: rotate Majoranas across a bond (exp(-i eps Z_x0 Z_x0+1)-like Gaussian unitary)
        R = givens(2 * N, 2 * x0 + 1, 2 * x0 + 2, eps)
        Gp = R @ G @ R.T
        tmax = tmax or (12 + l + 10) / V
        ts = np.linspace(0, tmax, steps)
        U1 = expm(A * (ts[1] - ts[0]))
        GA0 = sub(G, sites); W = modular(GA0); Wg = geo_W(l)
        S0, K0, Kg0 = entropy(GA0), expect_K(W, GA0), expect_K(Wg, GA0)
        rows = []; Gt = Gp.copy()
        for t in ts:
            GA = sub(Gt, sites)
            rows.append((t, entropy(GA) - S0, expect_K(W, GA) - K0, expect_K(Wg, GA) - Kg0))
            Gt = U1 @ Gt @ U1.T
        return np.array(rows)

    print()
    t2 = {}
    for l in [8, 16, 32]:
        for eps in [0.02, 0.05, 0.1, 0.2]:
            r = kick_run(l, eps)
            dS, dK, dKg = r[:, 1], r[:, 2], r[:, 3]
            rel = dK - dS
            scale = np.max(np.abs(dKg))
            t2[l, eps] = (r, np.max(np.abs(dS - dKg)) / scale, rel.min(), np.max(rel))
            print(f"T2 l={l:2d} eps={eps:<4}: max|dS-dKgeo|/max|dKgeo| = {t2[l,eps][1]:.4f}   "
                  f"rel.entropy min {rel.min():+.1e} max {rel.max():.2e}")
    # B3: relative entropy >= 0 and scales eps^2
    B3_pos = all(v[2] > -1e-9 for v in t2.values())
    slopes = []
    for l in [8, 16, 32]:
        e = np.array([0.02, 0.05, 0.1, 0.2]); rmax = np.array([t2[l, x][3] for x in e])
        slopes.append(np.polyfit(np.log(e), np.log(rmax), 1)[0])
    print("B3 relative entropy >= 0:", B3_pos, "  eps-scaling slopes:", np.round(slopes, 3))
    B3 = B3_pos and all(abs(s - 2) < 0.2 for s in slopes)

    # ---- T3 global quench: ground state of h0 = 1.1, evolve with h = 1
    print()
    Gq = ground(bdg(N, h=np.full(N, 1.1)))
    t3 = {}
    for l in [16, 32]:
        sites = list(range(mid - l // 2, mid - l // 2 + l))
        GA0 = sub(G, sites); Wg = geo_W(l); W = modular(GA0)
        S0, Kg0, K0 = entropy(GA0), expect_K(Wg, GA0), expect_K(W, GA0)
        ts = np.linspace(0, 1.5 * l / V, 50); U1 = expm(A * (ts[1] - ts[0]))
        Gt = Gq.copy(); rows = []
        for t in ts:
            GA = sub(Gt, sites)
            rows.append((t, entropy(GA) - S0, expect_K(Wg, GA) - Kg0, expect_K(W, GA) - K0))
            Gt = U1 @ Gt @ U1.T
        t3[l] = np.array(rows)
        r = t3[l]
        print(f"T3 l={l}: dS t=0 {r[0,1]:+.4f} -> end {r[-1,1]:+.4f};  dKgeo t=0 {r[0,2]:+.4f} -> end {r[-1,2]:+.4f};"
              f"  ratio dS/dKgeo at end {r[-1,1]/r[-1,2]:.2f}")

    print("\nBenchmarks:", {"B1": B1, "B2": B2, "B3": B3})

    # ---------------- plots ----------------
    fig, ax = plt.subplots(2, 3, figsize=(15, 8.6))
    ax[0, 0].plot(np.log(ls), Sl, "o"); ax[0, 0].plot(np.log(ls), np.polyval(np.polyfit(np.log(ls), Sl, 1), np.log(ls)), "-")
    ax[0, 0].set_xlabel("ln l"); ax[0, 0].set_ylabel("S (nats)"); ax[0, 0].set_title(f"B2: central charge c = {c:.3f}")
    l, share, err, W, Wg = t1[-1]
    prof = np.array([W[m, m + 1] for m in range(2 * l - 1)]); profg = np.array([Wg[m, m + 1] for m in range(2 * l - 1)])
    ax[0, 1].plot(prof, ".", label="exact K"); ax[0, 1].plot(profg, "-", label="geometric K")
    ax[0, 1].set_xlabel("Majorana bond inside interval"); ax[0, 1].set_ylabel("coupling")
    ax[0, 1].set_title(f"T1: modular Hamiltonian, l = {l}"); ax[0, 1].legend()
    ax[0, 2].plot([x[0] for x in t1], [x[2] for x in t1], "o-", label="profile error")
    ax[0, 2].plot([x[0] for x in t1], [1 - x[1] for x in t1], "s-", label="non-nearest-neighbour share")
    ax[0, 2].set_xscale("log", base=2); ax[0, 2].set_yscale("log"); ax[0, 2].set_xlabel("l")
    ax[0, 2].set_title("T1: departure from local geometry"); ax[0, 2].legend()
    r = t2[32, 0.05][0]
    ax[1, 0].plot(r[:, 0], r[:, 1], label="dS"); ax[1, 0].plot(r[:, 0], r[:, 2], "--", label="d<K exact>")
    ax[1, 0].plot(r[:, 0], r[:, 3], ":", label="d<K geometric>")
    ax[1, 0].set_xlabel("time"); ax[1, 0].set_title("T2: excitation enters interval (l=32, eps=0.05)"); ax[1, 0].legend()
    for l in [8, 16, 32]:
        e = [0.02, 0.05, 0.1, 0.2]
        ax[1, 1].plot(e, [t2[l, x][1] for x in e], "o-", label=f"l={l}")
    ax[1, 1].set_xscale("log"); ax[1, 1].set_yscale("log"); ax[1, 1].set_xlabel("kick strength eps")
    ax[1, 1].set_ylabel("max|dS - dKgeo| / max|dKgeo|"); ax[1, 1].set_title("T2: geometric first-law mismatch"); ax[1, 1].legend()
    for l in [16, 32]:
        r = t3[l]
        ax[1, 2].plot(r[:, 0] * V / l, r[:, 1], label=f"dS, l={l}")
        ax[1, 2].plot(r[:, 0] * V / l, r[:, 2], "--", label=f"dKgeo, l={l}")
    ax[1, 2].set_xlabel("v t / l"); ax[1, 2].set_title("T3: global quench (out of equilibrium)"); ax[1, 2].legend()
    plt.tight_layout(); plt.savefig("entanglement_equilibrium_v1.png", dpi=150)
    print("saved entanglement_equilibrium_v1.png")
