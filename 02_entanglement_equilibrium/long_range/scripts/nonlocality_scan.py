"""Non-locality scan of the geometric first-law residual (preregistrations/prereg_nonlocality_scan.md)."""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.append(os.path.join(HERE, "..", "src"))
RES = os.environ.get("RESULTS_DIR", os.path.join(HERE, "..", "results")); os.makedirs(RES, exist_ok=True)
from multiprocessing import Pool
import numpy as np, pandas as pd
import free_fermion_first_law as ffl

LS = [8, 12, 16, 24, 32, 48, 64, 96, 128]
CONFIGS = [(1024, 0.0, np.inf)] + [(1024, lam, a) for lam in (0.25, 0.5) for a in (2.5, 3.0, 3.5, 5.0, 6.0)] \
          + [(2048, 0.5, 3.0), (2048, 0.0, np.inf)]

def job(cfg):
    N, lam, alpha = cfg; t = time.time()
    rows = ffl.first_law(N, LS, "inside", 2.0, lam=lam, alpha=alpha)
    for r in rows: r["runtime_s"] = time.time() - t
    return rows

if __name__ == "__main__":
    with Pool(5) as p:
        out = p.map(job, sorted(CONFIGS, key=lambda c: -c[0]), chunksize=1)
    df = pd.DataFrame([r for rows in out for r in rows])
    df.to_csv(os.path.join(RES, "nonlocality_scan.csv"), index=False)
    print(df.pivot_table(index="l", columns=["N", "lam", "alpha"], values="mismatch").to_string(float_format=lambda v: f"{v:.2e}"))
