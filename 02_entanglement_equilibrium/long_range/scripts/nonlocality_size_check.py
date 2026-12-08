"""Exploratory (post hoc, not pre-registered): N = 2048 size check at alpha = 3.5 and 2.5, lambda = 0.5."""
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
def job(a): return ffl.first_law(2048, LS, "inside", 2.0, lam=0.5, alpha=a)
if __name__ == "__main__":
    with Pool(2) as p: out = p.map(job, [3.5, 2.5])
    pd.DataFrame([r for rows in out for r in rows]).to_csv(os.path.join(RES, "nonlocality_size_check.csv"), index=False)
