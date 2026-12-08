"""Many-bump first-law responses for the local-profile fit (prereg_bookkeeping_decomposition.md)."""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.append(os.path.join(HERE, "..", "src"))
RES = os.environ.get("RESULTS_DIR", os.path.join(HERE, "..", "results")); os.makedirs(RES, exist_ok=True)
from multiprocessing import Pool
import numpy as np, scipy.sparse as spr
import first_law_response as flr

N, LMAX = 1024, 64
WIDTHS = (1.0, 1.5, 2.5)
CONFIGS = [(0.0, np.inf), (0.5, 3.25), (0.5, 3.5), (0.5, 3.75)]

def job(cfg):
    lam, alpha = cfg
    ring = flr.Ring(N, lam, alpha)
    a, sites, rows, A_, B_ = ring.interval(LMAX)
    centres = np.arange(A_ - LMAX / 4, B_ + LMAX / 4 + 1e-9, 0.5)
    Vh = ring.V.conj().T; Vr = ring.V[rows]
    out_dG, out_meta = [], []
    for sig in WIDTHS:
        for x0 in centres:
            dc = ring.bump_scale(x0, sig, "mid")
            keep = np.abs(dc) > 1e-14 * np.abs(dc).max()
            dA = spr.coo_matrix((2 * dc[keep] * ring.bc[keep], (ring.j[keep], ring.k[keep])), shape=(2 * N, 2 * N)).tocsr()
            dA = dA - dA.T
            X = Vh @ (1j * (dA @ ring.V))
            dGA = ring.s0 * np.real(1j * (Vr @ (ring.F * X) @ Vr.conj().T))
            out_dG.append(dGA.astype(np.float64)); out_meta.append((sig, x0))
    tag = "inf" if not np.isfinite(alpha) else f"{alpha:g}"
    np.savez_compressed(os.path.join(RES, f"decomp_bumps_lam{lam:g}_a{tag}.npz"), dGA=np.array(out_dG), meta=np.array(out_meta),
                        rows=rows, GA=ring.G[np.ix_(rows, rows)], v=ring.v)
    return cfg, len(out_dG)

if __name__ == "__main__":
    with Pool(4) as p:
        for r in p.imap_unordered(job, CONFIGS): print(r, flush=True)
