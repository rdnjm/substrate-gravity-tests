"""Confirmation runs (preregistrations/prereg_nonlocality_confirmation.md)."""
import os
os.environ.setdefault("OMP_NUM_THREADS", "2"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
import sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.append(os.path.join(HERE, "..", "src"))
RES = os.environ.get("RESULTS_DIR", os.path.join(HERE, "..", "results")); os.makedirs(RES, exist_ok=True)
from multiprocessing import Pool
import pandas as pd
import free_fermion_first_law as ffl
LS = [8, 12, 16, 24, 32, 48, 64, 96, 128]
CONFIGS = [(2048, lam, a) for lam in (0.5, 0.25) for a in (3.25, 3.5, 3.75)] + [(1024, 0.5, 3.25), (1024, 0.5, 3.75)]
def job(c):
    N, lam, a = c
    return ffl.first_law(N, LS, "inside", 2.0, lam=lam, alpha=a)
if __name__ == "__main__":
    with Pool(3) as p: out = p.map(job, CONFIGS, chunksize=1)
    pd.DataFrame([r for rows in out for r in rows]).to_csv(os.path.join(RES, "nonlocality_confirmation.csv"), index=False)
