# REVIEW NOTE (added 3 Dec 2026; code below unchanged).
# Uses multiprocessing.Pool, which fails in sandboxed Windows environments; running job() serially reproduces all 18
# lines of coloured_noise_slowframe_converged_output.txt. The 5-20 % detectability criterion was chosen post hoc (7 Nov)
# after the 1e-9 criterion failed to converge; no pre-registration covers the coloured-noise tests.
"""Converged slow-frame blocking thresholds (replaces the 4.0x / 1.8x numbers quoted from coloured_noise_slowframe.py).

Problem with the original criterion ("any E_N > 1e-9 at any sampled time"): in the slow frame (x, p~ = p - y) with p~
starting in vacuum, the noise enters smoothly (x-noise grows ~ dt^2 at short times) while the coupling builds
entanglement ~ dt, so a tiny transient always exists at short enough times and the threshold grows ~ 1/dt without limit.
A well-posed criterion asks for entanglement a detector could resolve: max E_N >= a fixed fraction (5-20 %) of the
noiseless maximum (0.020). That threshold converges in dt.
Initial conditions: 'repo' = p~ in vacuum, filter stationary (as in coloured_noise_slowframe.py);
                    'oct'  = p in vacuum, filter stationary (as in coloured_noise_note.md).
Runtime ~10 min on 6 cores.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from multiprocessing import Pool
import coloured_noise_entanglement as m

LAM, T = 0.02, 600.0


def run(S0, wc, dt, init):
    m.LAM = LAM
    A, Q = m.drift(wc), m.diffusion(S0); Phi, Qd = m.discretise(A, Q, dt)
    V = np.zeros((6, 6)); V[:4, :4] = 0.5 * np.eye(4); sy = S0 / (2 * wc)
    if init == "oct":
        V[4, 4] = V[5, 5] = sy
    else:
        for p, y in ((1, 4), (3, 5)):
            V[y, y] = sy; V[p, p] += sy; V[p, y] = V[y, p] = sy
    M = np.zeros((4, 6)); M[0, 0] = M[2, 2] = 1; M[1, 1], M[1, 4] = 1, -1; M[3, 3], M[3, 5] = 1, -1
    best = 0.0
    for _ in range(int(T / dt)):
        V = Phi @ V @ Phi.T + Qd; best = max(best, m.log_neg(M @ V @ M.T))
    return best


def crit(f, lo=0.5, hi=1e7, it=14):
    for _ in range(it):
        mid = np.sqrt(lo * hi); lo, hi = (mid, hi) if f(mid) else (lo, mid)
    return np.sqrt(lo * hi)


def job(a):
    init, wc, dt, thr = a
    return init, wc, dt, thr, crit(lambda kk: run(kk * LAM, wc, dt, init) > thr)


if __name__ == "__main__":
    jobs = [("repo", 10.0, dt, 1e-9) for dt in (0.02, 0.005)]                       # old criterion: not converged
    jobs += [("repo", wc, 0.02, thr) for wc in (3.0, 10.0, 30.0, 100.0) for thr in (1e-3, 2e-3, 4e-3)]
    jobs += [("repo", wc, 0.005, 2e-3) for wc in (30.0, 100.0)]                        # dt check
    jobs += [("oct", 10.0, dt, 1e-9) for dt in (0.02, 0.005)]                         # Oct note: converged
    with Pool(6) as p:
        res = p.map(job, jobs)
    for init, wc, dt, thr, k in sorted(res, key=lambda r: (r[0], r[1], r[3], -r[2])):
        print(f"init={init:4s} wc={wc:5.0f} E_N>{thr:.0e} dt={dt:.3f}: k_crit = {k:9.4g} (k/wc = {k/wc:7.3g}); "
              f"noise at the oscillator frequency at blocking = {k/(1+wc**2):.3g} x white threshold")
