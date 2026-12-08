"""Reproduce the geometric first-law check (results/check_first_law_richardson.csv)."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.append(os.path.join(HERE, "..", "src"))
RES = os.environ.get("RESULTS_DIR", os.path.join(HERE, "..", "results")); os.makedirs(RES, exist_ok=True)
import pandas as pd
import free_fermion_first_law as ffl

rows = []
for N in (400, 800):
    for where in ("inside", "outside"):
        for l in (8, 12, 16, 24, 32, 48, 96):
            for sig in ((2.0, l / 8) if N == 400 else (2.0,)):
                rows += ffl.first_law(N, [l], where, sig)
df = pd.DataFrame(rows); df["bump"] = df.sig.map(lambda s: "width 2" if s == 2.0 else "width l/8")
df.to_csv(os.path.join(RES, "check_first_law_richardson.csv"), index=False)
print(df.pivot_table(index="l", columns=["where", "bump", "N"], values="mismatch").to_string(float_format=lambda v: f"{v:.1e}"))
