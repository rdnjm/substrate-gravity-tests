"""Scaling check for coloured_noise_entanglement.py: how much high-frequency noise is needed to block
entanglement when the noise is quiet below wc, and does that depend on the gravity coupling?"""
import numpy as np, time
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import coloured_noise_entanglement as m

def k_crit(wc, lo=0.3, hi=3e4, iters=13):
    for _ in range(iters):
        mid = np.sqrt(lo * hi)
        if m.run(mid * Sw, wc)[0].max() > 1e-9: lo = mid
        else: hi = mid
    return np.sqrt(lo * hi)

for lam in (0.02, 0.005):
    m.LAM = lam
    t0 = time.time(); Sw = m.critical_white(); 
    print(f"lam={lam}: white threshold Sw = {Sw:.4g}  ({time.time()-t0:.0f}s)")
    ks = []
    for wc in (3.0, 10.0, 30.0, 100.0):
        k = k_crit(wc); ks.append(k)
        print(f"   wc={wc:>5}: need high-freq level {k:7.3g} x Sw;  level at oscillator freq = {k/(1+wc**2):.3g} x Sw;"
              f"  fast-jitter variance ~ k/wc = {k/wc:.3g}", flush=True)
    wcs = np.array([3, 10, 30, 100.0])
    print(f"   scaling: k_crit ~ wc^{np.polyfit(np.log(wcs[1:]), np.log(ks[1:]), 1)[0]:.2f}")
