"""
Can 'high-frequency-only' gravitational noise keep gravity non-entangling?

Two identical oscillators (frequency w = 1, mass 1, hbar = 1) start in their ground states and
interact through a weak gravity-like coupling  H_int = lam * x1 * x2.
Each mass also feels an independent classical random force F_a(t) with spectrum
    flat (white):      S(W) = S0
    high-pass:         S(W) = S0 * W^2 / (W^2 + wc^2)      (quiet below wc)
The high-pass force is made exactly by a first-order filter, F = eta - wc*y, dy/dt = -wc*y + eta,
with white eta, so the whole system is linear-Gaussian and the covariance obeys an exact
Lyapunov equation (no Monte Carlo). Entanglement: logarithmic negativity E_N from the
covariance matrix (vacuum variance 1/2).

Benchmark: for white noise, Fabiano et al. (arXiv:2603.26075, Eq. 25 with beta = 0) give the
initial-rate condition  entangling iff  Gamma < 2|g|,  i.e. S0 < |lam| in these units.
Requires numpy, scipy, matplotlib.
"""
import numpy as np
from scipy.linalg import expm
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

LAM = 0.02          # gravity-like coupling (in units of m w^2); real gravity is far weaker, only ratios matter
T, DT = 600.0, 0.02 # long enough for several entanglement build-up cycles (beat period ~ 2 pi / lam)

def drift(wc):
    # state z = (x1, p1, x2, p2, y1, y2)
    A = np.zeros((6, 6))
    A[0, 1] = 1; A[2, 3] = 1
    A[1, 0] = -1; A[3, 2] = -1
    A[1, 2] = -LAM; A[3, 0] = -LAM
    A[1, 4] = -wc; A[3, 5] = -wc          # F_a = eta_a - wc*y_a
    A[4, 4] = -wc; A[5, 5] = -wc          # dy = -wc*y + eta
    return A

def diffusion(S0):
    B = np.zeros((6, 2)); B[1, 0] = B[4, 0] = 1; B[3, 1] = B[5, 1] = 1   # same eta drives p_a and y_a
    return S0 * B @ B.T

def discretise(A, Q, dt):
    # Van Loan: exact transition and integrated noise over one step
    n = A.shape[0]
    M = np.zeros((2 * n, 2 * n)); M[:n, :n] = -A; M[:n, n:] = Q; M[n:, n:] = A.T
    E = expm(M * dt)
    Phi = E[n:, n:].T
    Qd = Phi @ E[:n, n:]
    return Phi, (Qd + Qd.T) / 2

def log_neg(V):
    # V: 4x4 covariance of (x1,p1,x2,p2); partial transpose flips p2
    P = np.diag([1, 1, 1, -1.0]); Vt = P @ V @ P
    Om = np.kron(np.eye(2), np.array([[0, 1], [-1, 0]]))
    nu = np.sort(np.abs(np.linalg.eigvals(1j * Om @ Vt)))[0]
    return max(0.0, -np.log(2 * nu))

def run(S0, wc, T=T, dt=DT):
    A = drift(wc); Q = diffusion(S0)
    Phi, Qd = discretise(A, Q, dt)
    V = np.zeros((6, 6)); V[:4, :4] = 0.5 * np.eye(4)
    if wc > 0:   # start the filter in its stationary state, so the noise is stationary from t = 0
        V[4, 4] = V[5, 5] = S0 / (2 * wc)
    steps = int(T / dt); EN = np.empty(steps); heat = np.empty(steps)
    for k in range(steps):
        V = Phi @ V @ Phi.T + Qd
        EN[k] = log_neg(V[:4, :4]); heat[k] = V[1, 1]
    return EN, heat

def critical_white(lo=1e-5, hi=1.0):
    for _ in range(40):
        mid = np.sqrt(lo * hi)
        if run(mid, 0.0)[0].max() > 1e-9: lo = mid
        else: hi = mid
    return hi

if __name__ == "__main__":
    EN0, _ = run(0.0, 0.0)
    print(f"no noise: max E_N = {EN0.max():.4f}  (gravity alone entangles)")
    Sw = critical_white()
    print(f"white noise: entanglement suppressed at all times for S0 >= {Sw:.4g}"
          f"   (paper's initial-rate threshold: S0 = |lam| = {LAM})")

    print("\nhigh-pass noise, same high-frequency level as k x the white threshold:")
    rows = []
    for wc in (10.0, 100.0):
        for k in (1, 10, 100, 1000, 1e4, 1e5):
            S0 = k * Sw
            EN, heat = run(S0, wc)
            low = S0 * 1 / (1 + wc ** 2)          # noise level at the oscillators' own frequency (W = 1)
            rows.append((wc, k, EN.max(), low / Sw, heat[-1]))
            print(f"  wc={wc:>5}  S0={k:>7g} x Sw:  max E_N = {EN.max():.4f}   "
                  f"noise at W=1 is {low/Sw:.3g} x Sw   final <p1^2> = {heat[-1]:.3g}")

    # plot
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    t = np.arange(1, int(T / DT) + 1) * DT
    ax[0].plot(t, EN0, label="no noise", color="#999")
    ax[0].plot(t, run(1.5 * Sw, 0.0)[0], label="white, 1.5x threshold", color="#2a6fdb")
    ax[0].plot(t, run(100 * Sw, 100.0)[0], label="high-pass (wc=100), 100x threshold", color="#d9822b")
    ax[0].set_xlabel("time (oscillator periods / 2π)"); ax[0].set_ylabel("entanglement E_N")
    ax[0].set_title("Gravity vs noise: two slow oscillators"); ax[0].legend(fontsize=8)
    for wc, mk in ((10.0, "o-"), (100.0, "s-")):
        r = [x for x in rows if x[0] == wc]
        ax[1].plot([x[1] for x in r], [x[2] for x in r], mk, label=f"high-pass, wc = {wc:g} w")
    ax[1].set_xscale("log"); ax[1].set_xlabel("high-frequency noise level / white threshold")
    ax[1].set_ylabel("max entanglement E_N"); ax[1].set_title("Quiet-at-low-frequency noise")
    ax[1].legend(fontsize=8)
    plt.tight_layout(); plt.savefig("coloured_noise_entanglement.png", dpi=150)
    print("saved coloured_noise_entanglement.png")
