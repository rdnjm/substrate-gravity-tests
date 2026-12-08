"""Write-back feedback-strength scan for v7 (results/v7_beta_scan_fine.csv)."""
import os, sys
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
from multiprocessing import Pool
import pandas as pd
import substrate_toy_model_v7 as m

def job(a):
    N, b, seed = a
    m.BETA = b
    r, _ = m.run_one((N, "write-back", seed, "own")); r["beta"] = b
    return r

if __name__ == "__main__":
    tasks = [(N, b, s) for N in (10, 12, 14, 16) for b in (0.3, 0.4, 0.5, 0.6, 0.7, 0.8) for s in range(10)]
    with Pool(5) as p:
        rows = p.map(job, tasks, chunksize=4)
    pd.DataFrame(rows).to_csv("v7_beta_scan_fine.csv", index=False)
