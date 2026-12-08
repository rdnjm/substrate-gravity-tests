# REVIEW NOTE (added 3 Dec 2026; code below unchanged).
# Superseded by coloured_noise_slowframe_converged.py: the 'any E_N > 1e-9' criterion used here does not converge in dt
# (README Corrections item 8). This script loops over wc = 3, 10, 30 only (30.6x / 10.6x / 4.03x); the retracted '1.8x'
# is the wc = 100 value from a run not in the archive (its own run_slow/crit at wc = 100 give 1.76x). It has no
# `if __name__ == "__main__"` guard, so importing it runs the full scan.
"""Slow-frame check: entanglement of (x, p~ = p - y), with p~ (not p) starting in vacuum.
F = eta - wc*y = dy/dt, so the momentum kick from the noise is y(t) - y(0): bounded jitter, not diffusion.
In the (x, p~) frame the only noise left enters x through  dx = (p~ + y) dt,  i.e. low-frequency displacement noise
with level S0/wc^2. Question: does blocking now need the LOW-frequency level to reach the white threshold (k ~ wc^2)?"""
import numpy as np
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import coloured_noise_entanglement as m

def run_slow(S0, wc, T=m.T, dt=m.DT):
    A, Q = m.drift(wc), m.diffusion(S0)
    Phi, Qd = m.discretise(A, Q, dt)
    sy = S0 / (2 * wc)
    V = np.zeros((6, 6)); V[:4, :4] = 0.5 * np.eye(4)
    for p, y in ((1, 4), (3, 5)):           # p = p~ + y with p~ in vacuum, y stationary
        V[y, y] = sy; V[p, p] += sy; V[p, y] = V[y, p] = sy
    Mmap = np.zeros((4, 6)); Mmap[0, 0] = Mmap[2, 2] = 1
    Mmap[1, 1], Mmap[1, 4] = 1, -1; Mmap[3, 3], Mmap[3, 5] = 1, -1
    best = 0.0
    for _ in range(int(T / dt)):
        V = Phi @ V @ Phi.T + Qd
        best = max(best, m.log_neg(Mmap @ V @ Mmap.T))
    return best

def crit(f, lo, hi, it=14):
    for _ in range(it):
        mid = np.sqrt(lo * hi)
        if f(mid) > 1e-9: lo = mid
        else: hi = mid
    return np.sqrt(lo * hi)

Sw = m.LAM   # white threshold equals lambda (verified)
print("no noise, slow frame:", round(run_slow(0.0, 10.0), 4))
for wc in (3.0, 10.0, 30.0):
    k = crit(lambda kk: run_slow(kk * Sw, wc), 0.5, 1e6)
    print(f"wc={wc:>4}: k_crit(slow, vacuum p~) = {k:9.4g}   k/wc = {k/wc:7.3g}   k/wc^2 = {k/wc**2:6.3g}"
          f"   -> low-freq noise at blocking = {k/(1+wc**2):.3g} x white threshold", flush=True)
