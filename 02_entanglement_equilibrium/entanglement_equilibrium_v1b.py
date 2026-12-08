"""
Entanglement-equilibrium test, part b: first-order first law with the geometric K.
(Added after v1 — see 'Deviations' in prereg_entanglement_equilibrium.md.)

Perturbation: ground state of H with a local field bump h_j = 1 + eps * f(j),
f = Gaussian bump. This changes rho_A at FIRST order in eps (unlike v1's unitary kick).
First derivatives by central differences (eps = +/-1e-4):
    S'      = dS/deps
    Kgeo'   = d<K_geo>/deps        (closed-form geometric modular Hamiltonian)
    Kex'    = d<K_exact>/deps      (only where all entanglement modes are resolvable)
First law: S' = Kex' exactly.  Geometric first law: S' = Kgeo' up to lattice corrections.
Mismatch m = (S' - Kgeo') / Kgeo'.
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from entanglement_equilibrium_v1 import bdg, ground, sub, entropy, modular, expect_K, geo_W
from entanglement_equilibrium_v1 import H0

N = 400
mid = N // 2
EPS = 1e-4
G0 = ground(bdg(N))

def resolvable(GA, tol=1e-12):
    nu = np.linalg.eigvalsh(1j * GA); nu = nu[nu > 0]
    return bool(np.all(1 - nu > tol))

def first_order(l, center, width):
    sites = list(range(mid - l // 2, mid - l // 2 + l))
    j = np.arange(N)
    f = np.exp(-0.5 * ((j - center) / width) ** 2)
    Gp = ground(bdg(N, h=H0 + EPS * f)); Gm = ground(bdg(N, h=H0 - EPS * f))
    A0, Ap, Am = sub(G0, sites), sub(Gp, sites), sub(Gm, sites)
    Wg = geo_W(l)
    Sd = (entropy(Ap) - entropy(Am)) / (2 * EPS)
    Kgd = (expect_K(Wg, Ap) - expect_K(Wg, Am)) / (2 * EPS)
    Kxd = np.nan
    if resolvable(A0):
        W = modular(A0)
        Kxd = (expect_K(W, Ap) - expect_K(W, Am)) / (2 * EPS)
    return Sd, Kgd, Kxd

if __name__ == "__main__":
    ls = [8, 12, 16, 24, 32, 48, 64]
    rows = []
    for l in ls:
        left = mid - l // 2
        cases = {
            "inside":  (left + (l - 1) / 2, max(l / 6, 1.0)),        # bump at interval centre
            "outside": (left - l / 2, max(l / 6, 1.0)),              # bump outside, half an interval away
        }
        for name, (c, w) in cases.items():
            Sd, Kgd, Kxd = first_order(l, c, w)
            m = (Sd - Kgd) / Kgd
            rows.append((l, name, Sd, Kgd, Kxd, m))
            ex = f"  exact-K first law S'-Kex' = {Sd-Kxd:+.1e}" if not np.isnan(Kxd) else "  (exact K not resolvable)"
            print(f"l={l:2d} {name:7s}: S'={Sd:+.5e}  Kgeo'={Kgd:+.5e}  mismatch m={m:+.4f}{ex}")

    # second-order check at l=8 (all modes resolvable): relative entropy ~ eps^2
    l = 8; sites = list(range(mid - 4, mid + 4)); j = np.arange(N)
    f = np.exp(-0.5 * ((j - (mid - 0.5)) / 1.5) ** 2)
    A0 = sub(G0, sites); W = modular(A0)
    es = np.array([1e-3, 3e-3, 1e-2, 3e-2]); rel = []
    for e in es:
        Ae = sub(ground(bdg(N, h=H0 + e * f)), sites)
        rel.append(expect_K(W, Ae) - expect_K(W, A0) - (entropy(Ae) - entropy(A0)))
    slope = np.polyfit(np.log(es), np.log(rel), 1)[0]
    print(f"\nB3 (first-order perturbation, l=8): relative entropy {np.array(rel)}  slope {slope:.3f} (expect 2)")

    # plot
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    for name, mk in [("inside", "o-"), ("outside", "s-")]:
        r = [x for x in rows if x[1] == name]
        ax[0].plot([x[0] for x in r], [abs(x[5]) for x in r], mk, label=f"bump {name}")
    ax[0].set_xscale("log", base=2); ax[0].set_yscale("log")
    ax[0].set_xlabel("interval length l"); ax[0].set_ylabel("|S' - Kgeo'| / |Kgeo'|")
    ax[0].set_title("First-order geometric first law: mismatch vs size"); ax[0].legend()
    ax[1].plot(es, rel, "o-"); ax[1].plot(es, rel[0] * (es / es[0]) ** 2, "--", label="slope 2")
    ax[1].set_xscale("log"); ax[1].set_yscale("log"); ax[1].set_xlabel("eps"); ax[1].set_ylabel("relative entropy")
    ax[1].set_title("Second order: relative entropy (l = 8)"); ax[1].legend()
    plt.tight_layout(); plt.savefig("entanglement_equilibrium_v1b.png", dpi=150)
    print("saved entanglement_equilibrium_v1b.png")
