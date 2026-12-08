"""Pre-registered runs (docs/preregistrations/prereg_everpresent_lambda_desi.md). Usage: python run_everpresent.py h1|h2"""
import os, sys, time
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
from multiprocessing import Pool
import everpresent_model1 as em, bao_likelihood as bl

H1_ALPHA = np.round(np.arange(0.001, 0.0201, 0.001), 4); H1_SEEDS = np.arange(1, 100001); H1_BATCH = 2500
H2_ALPHA = np.array([0.0005, 0.001, 0.002, 0.003, 0.004, 0.006, 0.008, 0.010, 0.012])
H2_LBAR3 = np.round(np.arange(1.50, 3.5001, 0.05), 2); H2_SEEDS = np.arange(1, 10001); H2_BATCH = 1000

def h1_batch(seeds):
    xi = em.xi_for_seeds(seeds); out = []
    for al in H1_ALPHA:
        o = em.simulate_bao(xi, al); T = em.templates_from_bao(o); c2, B = bl.chi2_profiled(T)
        c2 = np.where(o["alive"], c2, np.nan)
        out.append((c2.astype(np.float32), (1 / o["H2_today"]).astype(np.float32), bl.hrd(B, o["H2_today"]).astype(np.float32)))
    return out

def h2_batch(seeds):
    xi = em.xi_for_seeds(seeds); ns = len(seeds); nl = len(H2_LBAR3)
    cols = np.tile(np.arange(ns), nl); lbar = 3 * np.repeat(H2_LBAR3, ns); out = []
    for al in H2_ALPHA:
        o = em.simulate_bao(xi, al, lbar=lbar, cols=cols); T = em.templates_from_bao(o); c2, B = bl.chi2_profiled(T)
        c2 = np.where(o["alive"], c2, np.nan)
        out.append((c2.reshape(nl, ns).astype(np.float32), (1 / o["H2_today"]).reshape(nl, ns).astype(np.float32)))
    return out

if __name__ == "__main__":
    mode = sys.argv[1]; t0 = time.time()
    if mode == "h1":
        batches = [H1_SEEDS[i:i + H1_BATCH] for i in range(0, len(H1_SEEDS), H1_BATCH)]
        with Pool(3) as p: res = p.map(h1_batch, batches, chunksize=1)
        chi2 = np.stack([np.concatenate([r[k][0] for r in res]) for k in range(len(H1_ALPHA))])
        Om = np.stack([np.concatenate([r[k][1] for r in res]) for k in range(len(H1_ALPHA))])
        hrd = np.stack([np.concatenate([r[k][2] for r in res]) for k in range(len(H1_ALPHA))])
        np.savez_compressed(os.path.join(HERE, "h1_chi2.npz"), alpha=H1_ALPHA, seeds=H1_SEEDS, chi2=chi2, Om=Om, hrd=hrd)
    else:
        batches = [H2_SEEDS[i:i + H2_BATCH] for i in range(0, len(H2_SEEDS), H2_BATCH)]
        with Pool(3) as p: res = p.map(h2_batch, batches, chunksize=1)
        chi2 = np.stack([np.concatenate([r[k][0] for r in res], axis=1) for k in range(len(H2_ALPHA))])
        Om = np.stack([np.concatenate([r[k][1] for r in res], axis=1) for k in range(len(H2_ALPHA))])
        np.savez_compressed(os.path.join(HERE, "h2_chi2.npz"), alpha=H2_ALPHA, lbar3=H2_LBAR3, seeds=H2_SEEDS, chi2=chi2, Om=Om)
    print(mode, "done", f"{time.time() - t0:.0f}s")
