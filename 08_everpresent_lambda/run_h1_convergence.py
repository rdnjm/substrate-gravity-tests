"""POST HOC convergence check (not pre-registered): H1 at alpha = 0.005 and 0.007 with 900,000 new seeds
(100,001-1,000,000), because the pre-registered H1 result was Monte Carlo-limited (ESS ~ 2)."""
import os, sys, time
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
from multiprocessing import Pool
import everpresent_model1 as em, bao_likelihood as bl
ALPHA = [0.005, 0.007]; SEEDS = np.arange(100001, 1000001); BATCH = 2500
def batch(seeds):
    xi = em.xi_for_seeds(seeds); out = []
    for al in ALPHA:
        o = em.simulate_bao(xi, al); c2, B = bl.chi2_profiled(em.templates_from_bao(o))
        out.append(np.where(o["alive"], c2, np.nan).astype(np.float32))
    return out
if __name__ == "__main__":
    t0 = time.time()
    with Pool(3) as p: res = p.map(batch, [SEEDS[i:i + BATCH] for i in range(0, len(SEEDS), BATCH)], chunksize=1)
    chi2 = np.stack([np.concatenate([r[k] for r in res]) for k in range(len(ALPHA))])
    np.savez_compressed(os.path.join(HERE, "h1_convergence_chi2.npz"), alpha=ALPHA, seeds=SEEDS, chi2=chi2)
    print("done", f"{time.time() - t0:.0f}s")
