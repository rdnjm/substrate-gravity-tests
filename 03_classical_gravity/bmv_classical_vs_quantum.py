# REVIEW NOTE (added 3 Dec 2026; code below unchanged).
# The docstring names the witness |<XZ>+<ZX>|, but the code optimises over the general family of perpendicular axis
# pairs (separable bound W <= 1 holds for this family). Dephasing acts only during the 2.5 s free evolution; if the
# full ~3.5 s flight of Bose et al. dephases, the optimal-witness threshold is ~0.02 /s instead of ~0.03 /s. The
# printed 'witness detects it up to gamma*t = 0.07' is the first failing grid point (grid step 0.01).
"""
BMV toy test: can gravity entangle two masses?
Tests mechanism #1: "the rendered output (spacetime/gravity) is classical".

Each mass is a qubit: |0> = left position, |1> = right position.
Both start in |+> (superposed between two positions).

Three models of gravity:
  A. quantum    : gravity is a quantum channel -> phase phi_ij = G m^2 t / (hbar r_ij) on |ij>
  B. mean-field : classical field sourced by each mass's AVERAGE position (Schrodinger-Newton style)
  C. stochastic : classical field sourced by a NOISY READING of each mass's position, plus feedback
                  (Oppenheim-style classical-quantum coupling; it is LOCC, so it can never entangle)

Observables: negativity (entanglement measure) and Chevalier et al. witness |<XZ>+<ZX>|... (see below).
Also: maximum environmental dephasing the quantum signal survives.

Requires: numpy, matplotlib
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ---------- physical parameters (Bose et al. 2017 style) ----------
G, HBAR = 6.674e-11, 1.0546e-34
m = 1e-14          # kg
dx = 250e-6        # superposition size
dmin = 200e-6      # closest approach (R of mass 1 to L of mass 2)
T = 2.5            # s, interaction time

pos1 = np.array([0.0, dx])                 # mass 1: L, R
pos2 = np.array([dx + dmin, 2 * dx + dmin])  # mass 2: L, R
R = np.abs(pos1[:, None] - pos2[None, :])  # r_ij
PHI = G * m**2 * T / (HBAR * R)            # total phase accumulated on |ij>
DPHI = PHI[1, 0] + PHI[0, 1] - PHI[0, 0] - PHI[1, 1]   # entangling phase

# ---------- quantum helpers ----------
I2 = np.eye(2); X = np.array([[0, 1], [1, 0]], complex)
Y = np.array([[0, -1j], [1j, 0]]); Z = np.diag([1., -1.]).astype(complex)
plus = np.array([1, 1], complex) / np.sqrt(2)

def negativity(rho):
    r = rho.reshape(2, 2, 2, 2).transpose(0, 3, 2, 1).reshape(4, 4)   # partial transpose on B
    ev = np.linalg.eigvalsh((r + r.conj().T) / 2)
    return float(np.sum(np.abs(ev[ev < 0])))

def best_witness(rho, samples=3000, seed=0):
    """W = |<A x B> + <A' x B'>| with A perpendicular to A' and B perpendicular to B'
    (Chevalier, Paige & Kim 2020 family, e.g. <X Z> + <Y Y>). Separable states give W <= 1,
    so W > 1 certifies entanglement using only two pairs of local spin measurements.
    Optimised by random search over the measurement axes."""
    rng = np.random.default_rng(seed)
    t = rho.reshape(2, 2, 2, 2)
    paulis = [X, Y, Z]
    C = np.array([[np.real(np.trace(rho @ np.kron(P, Q))) for Q in paulis] for P in paulis])

    def frame():
        q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
        return q[:, 0], q[:, 1]

    best = 0.0
    for _ in range(samples):
        a, a2 = frame(); b, b2 = frame()
        best = max(best, abs(a @ C @ b + a2 @ C @ b2))
    return float(best)

def dephase(rho, gamma_t):
    """independent environmental dephasing on both qubits, total strength gamma*t"""
    f = np.exp(-gamma_t)
    K = np.array([[1, f], [f, 1]])
    return rho * np.kron(K, K)

# ---------- model A: quantum gravity ----------
def model_quantum(gamma_t=0.0):
    psi = np.kron(plus, plus) * np.exp(-1j * PHI.reshape(-1))
    rho = np.outer(psi, psi.conj())
    return dephase(rho, gamma_t)

# ---------- model B: mean-field classical ----------
def model_meanfield(gamma_t=0.0, steps=200):
    a, b = plus.copy(), plus.copy()
    dt = 1.0 / steps
    for _ in range(steps):
        p1, p2 = np.abs(a)**2, np.abs(b)**2
        ph1 = PHI @ p2          # mass 1 at i feels the AVERAGE field of mass 2
        ph2 = p1 @ PHI          # and vice versa
        a = a * np.exp(-1j * ph1 * dt); b = b * np.exp(-1j * ph2 * dt)
    psi = np.kron(a, b)
    return dephase(np.outer(psi, psi.conj()), gamma_t)

# ---------- model C: stochastic classical (measure + feedback) ----------
def model_stochastic(sigma, steps=100, traj=400, rng=None):
    """sigma = readout noise of the classical field (per unit time, in units of dx).
    Small sigma: field reads position precisely -> strong decoherence.
    Large sigma: field is noisy -> random phase kicks (diffusion).
    Every step is local measurement + feedback = LOCC, so output is always separable."""
    rng = rng or np.random.default_rng(0)
    dt = 1.0 / steps
    xs = np.array([0.0, 1.0])
    rho_avg = np.zeros((4, 4), complex)
    for _ in range(traj):
        psi = np.kron(plus, plus)
        for _ in range(steps):
            t = psi.reshape(2, 2)
            # noisy classical readings of each mass position
            p1 = np.sum(np.abs(t)**2, 1); p2 = np.sum(np.abs(t)**2, 0)
            x1 = rng.choice(2, p=p1 / p1.sum()); x2 = rng.choice(2, p=p2 / p2.sum())
            r1 = x1 + rng.normal(0, sigma / np.sqrt(dt))
            r2 = x2 + rng.normal(0, sigma / np.sqrt(dt))
            # weak-measurement back-action (Gaussian Kraus)
            k1 = np.exp(-(r1 - xs)**2 * dt / (4 * sigma**2))
            k2 = np.exp(-(r2 - xs)**2 * dt / (4 * sigma**2))
            t = (k1[:, None] * t) * k2[None, :]
            # feedback: each mass feels the field computed from the OTHER's classical reading
            w2 = np.array([1 - r2, r2]); w1 = np.array([1 - r1, r1])
            ph1 = PHI @ w2; ph2 = w1 @ PHI
            t = (np.exp(-1j * ph1 * dt)[:, None] * t) * np.exp(-1j * ph2 * dt)[None, :]
            psi = t.reshape(-1); psi /= np.linalg.norm(psi)
        rho_avg += np.outer(psi, psi.conj())
    return rho_avg / traj

def coherence(rho):
    """average single-mass coherence |rho_LR| x 2 (1 = fully coherent superposition)"""
    t = rho.reshape(2, 2, 2, 2)
    r1 = np.einsum("ajbj->ab", t); r2 = np.einsum("iaib->ab", t)
    return float(abs(r1[0, 1]) + abs(r2[0, 1]))

if __name__ == "__main__":
    print("== Parameters ==")
    print(f"m={m:g} kg, dx={dx*1e6:.0f} um, closest={dmin*1e6:.0f} um, t={T} s")
    print("phases phi_ij (rad):\n", np.round(PHI, 3))
    print(f"entangling phase dphi = {DPHI:.3f} rad\n")

    # --- self-tests ---
    rho_sep = np.outer(np.kron(plus, plus), np.kron(plus, plus).conj())
    assert negativity(rho_sep) < 1e-12
    bell = np.array([1, 0, 0, 1]) / np.sqrt(2); assert abs(negativity(np.outer(bell, bell)) - 0.5) < 1e-12
    assert best_witness(rho_sep) <= 1 + 1e-9
    print("self-tests passed (product state: N=0, W<=1; Bell state: N=0.5)\n")

    rA, rB = model_quantum(), model_meanfield()
    print("== No environmental noise ==")
    print(f"A quantum    : negativity {negativity(rA):.4f}  witness {best_witness(rA):.3f}  coherence {coherence(rA):.3f}")
    print(f"B mean-field : negativity {negativity(rB):.4f}  witness {best_witness(rB):.3f}  coherence {coherence(rB):.3f}")

    sigmas = [0.3, 0.6, 1.0, 2.0, 4.0, 8.0]
    resC = []
    for s in sigmas:
        rC = model_stochastic(s, rng=np.random.default_rng(1))
        resC.append((s, negativity(rC), best_witness(rC), coherence(rC)))
        print(f"C stochastic sigma={s:<4}: negativity {resC[-1][1]:.4f}  witness {resC[-1][2]:.3f}  coherence {resC[-1][3]:.3f}")

    # --- how much environmental noise can the quantum signal survive? ---
    gts = np.linspace(0, 1.5, 151)
    NA = [negativity(model_quantum(g)) for g in gts]
    WA = [best_witness(model_quantum(g)) for g in gts]
    g_neg = gts[np.nonzero(np.array(NA) < 1e-9)[0][0]] if min(NA) < 1e-9 else np.inf
    g_wit = gts[np.nonzero(np.array(WA) <= 1)[0][0]] if min(WA) <= 1 else np.inf
    print(f"\nquantum entanglement survives dephasing up to gamma*t = {g_neg:.2f} (negativity)")
    print(f"witness detects it up to gamma*t = {g_wit:.2f} -> gamma < {g_wit/T:.3f} /s over {T} s")

    # --- dependence on mass ---
    ms = np.logspace(-15, -13, 400)
    neg_m = []
    for mm in ms:
        ph = G * mm**2 * T / (HBAR * R)
        psi = np.kron(plus, plus) * np.exp(-1j * ph.reshape(-1))
        neg_m.append(negativity(np.outer(psi, psi.conj())))

    fig, ax = plt.subplots(1, 3, figsize=(15, 4.3))
    ax[0].bar(["quantum", "mean-field"] + [f"stoch σ={s}" for s in sigmas],
              [negativity(rA), negativity(rB)] + [r[1] for r in resC],
              color=["#2a6fdb", "#999"] + ["#d9822b"] * len(sigmas))
    ax[0].set_ylabel("negativity (entanglement)"); ax[0].set_title("Does gravity entangle the masses?")
    ax[0].tick_params(axis="x", rotation=60)
    ax[1].plot([r[0] for r in resC], [r[3] for r in resC], "o-", color="#d9822b", label="stochastic classical")
    ax[1].axhline(coherence(rA), color="#2a6fdb", ls="--", label="quantum")
    ax[1].set_xscale("log"); ax[1].set_xticks(sigmas); ax[1].set_xticklabels([str(x) for x in sigmas]); ax[1].minorticks_off(); ax[1].set_xlabel("classical readout noise σ")
    ax[1].set_ylabel("remaining coherence"); ax[1].set_title("Classical gravity: decoherence vs diffusion")
    ax[1].legend()
    ax[2].plot(ms, neg_m, color="#2a6fdb"); ax[2].set_xscale("log")
    ax[2].axvline(m, color="grey", ls=":"); ax[2].set_xlabel("mass (kg)")
    ax[2].set_ylabel("negativity (quantum model)"); ax[2].set_title("Signal vs mass (t = 2.5 s)")
    plt.tight_layout(); plt.savefig("bmv_classical_vs_quantum.png", dpi=150)
    print("saved bmv_classical_vs_quantum.png")
