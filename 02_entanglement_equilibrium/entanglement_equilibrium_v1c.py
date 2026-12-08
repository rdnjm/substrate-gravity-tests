"""
Entanglement-equilibrium test, part c (T2c, pre-registered as D4): 'metric bump'.
Scale J and h together by (1 + eps f(x)): the chain stays locally critical, only the local
light speed changes - a small metric perturbation. First law with the geometric K:
S' = Kgeo' up to lattice corrections that should shrink with interval size l.
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.linalg import eigh
from entanglement_equilibrium_v1 import ground, sub, entropy, modular, expect_K, geo_W, energy

N, mid, EPS = 400, 200, 1e-4

def bdg_xy(N, Jb, hs):
    A = np.zeros((2 * N, 2 * N))
    for j in range(N):
        A[2*j, 2*j+1] += -2*hs[j]; A[2*j+1, 2*j] -= -2*hs[j]
    for j in range(N - 1):
        A[2*j+1, 2*j+2] += -2*Jb[j]; A[2*j+2, 2*j+1] -= -2*Jb[j]
    return A

def metric_state(eps, f_site, f_bond):
    return ground(bdg_xy(N, 1 + eps * f_bond, 1 + eps * f_site))

G0 = ground(bdg_xy(N, np.ones(N - 1), np.ones(N)))

def run(l, where):
    left = mid - l // 2; sites = list(range(left, left + l))
    c = left + (l - 1) / 2 if where == "inside" else left - l / 2
    w = max(l / 6, 1.0)
    xs, xb = np.arange(N), np.arange(N - 1) + 0.5
    fs, fb = np.exp(-0.5 * ((xs - c) / w) ** 2), np.exp(-0.5 * ((xb - c) / w) ** 2)
    Ap, Am, A0 = sub(metric_state(EPS, fs, fb), sites), sub(metric_state(-EPS, fs, fb), sites), sub(G0, sites)
    Wg = geo_W(l)
    Sd = (entropy(Ap) - entropy(Am)) / (2 * EPS)
    Kgd = (expect_K(Wg, Ap) - expect_K(Wg, Am)) / (2 * EPS)
    nu = np.linalg.eigvalsh(1j * A0); nu = nu[nu > 0]
    Kxd = np.nan
    if np.all(1 - nu > 1e-12):
        W = modular(A0); Kxd = (expect_K(W, Ap) - expect_K(W, Am)) / (2 * EPS)
    return Sd, Kgd, Kxd

if __name__ == "__main__":
    ls = [8, 12, 16, 24, 32, 48, 64, 96]
    res = {}
    for where in ["inside", "outside"]:
        for l in ls:
            Sd, Kgd, Kxd = run(l, where)
            m = (Sd - Kgd) / Kgd; res[where, l] = (Sd, Kgd, m)
            ex = f"  S'-Kex'={Sd-Kxd:+.1e}" if not np.isnan(Kxd) else ""
            print(f"{where:7s} l={l:3d}: S'={Sd:+.5e}  Kgeo'={Kgd:+.5e}  mismatch {m:+.4f}{ex}")
    for where in ["inside", "outside"]:
        ms = np.array([abs(res[where, l][2]) for l in ls])
        slope = np.polyfit(np.log(ls[2:]), np.log(ms[2:]), 1)[0]
        print(f"{where}: mismatch scaling exponent (l>=16) = {slope:+.2f}  -> falls with l: {bool(ms[-1] < ms[0] and slope < 0)}")
    fig, ax = plt.subplots(figsize=(6, 4.2))
    for where, mk in [("inside", "o-"), ("outside", "s-")]:
        ax.plot(ls, [abs(res[where, l][2]) for l in ls], mk, label=f"metric bump {where}")
    ax.plot(ls, [abs(res["inside", 8][2]) * 8 / l for l in ls], "k:", label="~1/l")
    ax.set_xscale("log", base=2); ax.set_yscale("log"); ax.set_xlabel("interval length l")
    ax.set_ylabel("|S' - Kgeo'| / |Kgeo'|"); ax.set_title("Geometric first law under a metric perturbation")
    ax.legend(); plt.tight_layout(); plt.savefig("entanglement_equilibrium_v1c.png", dpi=150)
    print("saved entanglement_equilibrium_v1c.png")
