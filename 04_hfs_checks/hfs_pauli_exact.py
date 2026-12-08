"""Exact Pauli-string Lanczos for the HFS size checks (added 3 Dec 2026; review findings M1 and M3 of the HFS slice).

M1: the committed N = 12 chain row (size_rows_12.json, hfs_size_alpha.csv) was computed with the memory-light
energy-basis 3-term recursion (hfs_probe_size.lanczos_3term), whose b_n are wrong inside the fit window (n = 19-20).
This script recomputes N = 12 with the exact (threshold-0) Pauli-string Lanczos with full re-orthogonalisation
(hfs_probe_size.pauli_lanczos_full) on the same Hamiltonian and seed stream (p14_seed), probe Z_0, b_1..b_24, and the
same window_robust_summary estimator.
M3: it also commits the 40-site chain run (job_inf('chain', 40, s, 24), 30 seeds) quoted in hfs_checks_note.md.

Runs serially (no multiprocessing). Usage: python hfs_pauli_exact.py size12 [chain|ladder] | chain40 | check10
(JSON into ./out; size12 chain -> size_rows_12_pauli_chain.json, ~5-10 s per seed). Committed on 3 Dec 2026: the
chain N = 12 run, the 40-site chain run and check10. The ladder N = 12 exact run was not completed (see note).
check10 recomputes N = 10 chain seeds 0-4 with the Pauli method and compares with the committed energy-basis b_n.
"""
import os, sys, json, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
import hfs_probe_size as hp

OUT = os.environ.get("HFS_OUT", os.path.join(HERE, "out")); os.makedirs(OUT, exist_ok=True)


def job(topo, n, s, steps=24):
    t = time.time()
    r = hp.job_inf((topo, n, s, steps))
    r["seconds"] = time.time() - t
    return r


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "size12":
        topo = sys.argv[2] if len(sys.argv) > 2 else "chain"
        rows = []
        for s in range(10):
            rows.append(job(topo, 12, s)); print(topo, 12, s, rows[-1]["alpha_mean"], rows[-1]["valid"],
                                                 f"{rows[-1]['seconds']:.1f}s", flush=True)
        json.dump(rows, open(f"{OUT}/size_rows_12_pauli_{topo}.json", "w"))
    elif mode == "chain40":
        rows = []
        for s in range(30):
            rows.append(job("chain", 40, s)); print("chain", 40, s, rows[-1]["alpha_mean"], f"{rows[-1]['seconds']:.1f}s", flush=True)
        json.dump(rows, open(f"{OUT}/inf_chain40.json", "w"))
    elif mode == "check10":
        ref = {r["seed"]: r for r in json.load(open(f"{OUT}/size_rows_le10.json")) if r["topo"] == "chain" and r["n"] == 10}
        rows = []
        for s in range(5):
            r = job("chain", 10, s); d = np.abs(np.array(r["b"]) - np.array(ref[s]["b"][:len(r["b"])]))
            rows.append(dict(seed=s, alpha_pauli=r["alpha_mean"], alpha_energy=ref[s]["alpha_mean"],
                             max_db_n_le17=float(d[:17].max()), db_20=float(d[19]), db_24=float(d[23])))
            print(rows[-1], flush=True)
        json.dump(rows, open(f"{OUT}/check10_pauli_vs_energy.json", "w"))
