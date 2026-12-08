"""Summaries of the HFS probe/size/precision runs (docs/preregistrations/prereg_hfs_probe_size_checks.md).

Reads ./out/*.json written by hfs_probe_size.py and writes hfs_probe_summary.csv, hfs_probe_site_alpha.csv,
hfs_size_alpha.csv and hfs_precision_check.csv into this folder (or into the directory given as the first
argument). The code that produced the saved CSVs was recovered from the session record. This script collects it,
with relative paths. The P1 verdict thresholds (separation >= 0.25, ratio band 1.8-2.1, falsifier < 0.10) are the
pre-registered ones.
"""
import os, sys, json
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.environ.get("HFS_OUT", os.path.join(HERE, "out"))
DEST = sys.argv[1] if len(sys.argv) > 1 else HERE
load = lambda f: json.load(open(os.path.join(OUT, f)))

# probe position (P1 separation and ratio band; diagonal dip)
P = pd.DataFrame(load("probe_rows.json"))
mid = {"chain10": [4, 5], "ladder2x5": [2, 7], "diag0": [2, 7], "diag1": [2, 7]}

def per_seed(g, sites):
    d = P[(P.graph == g) & (P.site.isin(sites))]
    return d.groupby("seed").alpha_mean.mean()

probes = {"site0": lambda g: [0], "middle": lambda g: mid[g], "average": lambda g: list(range(10))}
rows = []
for pn, f in probes.items():
    A = {g: per_seed(g, f(g)) for g in mid}
    c, l = A["chain10"], A["ladder2x5"]
    sep = l.mean() - c.mean()
    d0, d1 = A["diag0"], A["diag1"]
    D = d1.mean() - d0.mean()
    se = np.sqrt(d0.var(ddof=1) / 30 + d1.var(ddof=1) / 30)
    rows.append(dict(probe=pn, chain10=c.mean(), ladder2x5=l.mean(), diag0=d0.mean(), diag1=d1.mean(), sep=sep,
                     ratio=l.mean() / c.mean(),
                     P1="probe-robust" if (sep >= 0.25 and 1.8 <= l.mean() / c.mean() <= 2.1) else (
                         "FALSIFIER" if sep < 0.10 else "fails band"),
                     dip=D, dip_SE=se, dip_z=D / se))
pd.DataFrame(rows).to_csv(os.path.join(DEST, "hfs_probe_summary.csv"), index=False)

# site-resolved alpha
P.groupby(["graph", "site"]).alpha_mean.mean().unstack("site").round(3).to_csv(os.path.join(DEST, "hfs_probe_site_alpha.csv"))

# size dependence (N = 6-12)
S = pd.DataFrame(load("size_rows_le10.json") + load("size_rows_12.json"))
G = S.groupby(["topo", "n"]).alpha_mean.agg(["mean", "std", "count"])
G["se"] = G["std"] / np.sqrt(G["count"])
G.reset_index().to_csv(os.path.join(DEST, "hfs_size_alpha.csv"), index=False)

# energy-basis vs exact Lanczos precision
Q = pd.DataFrame(load("precision_rows.json"))
Q["dalpha"] = Q.alpha_energy - Q.alpha_exact
Q["db20"] = [abs(a[19] - b[19]) for a, b in zip(Q.b_energy, Q.b_exact)]
Q.drop(columns=["b_energy", "b_exact"]).to_csv(os.path.join(DEST, "hfs_precision_check.csv"), index=False)
print("wrote 4 CSVs to", DEST)
