"""Prism test (docs/preregistrations/prereg_prism_test.md): does a wavelength-matched velocity in K_geo remove the
long-range first-law excess?

Post-processing only. It reads the saved S' and K'_geo from results/nonlocality_scan.csv,
results/nonlocality_confirmation.csv and results/nonlocality_size_check.csv and writes prism_test.csv to the path
given as the first argument, else to $RESULTS_DIR, else to results/rerun/ (since 3 Dec 2026; it previously overwrote
the committed results/prism_test.csv). This is the code that produced the saved prism_test.csv. It was
recovered from the session record and now uses relative paths and the library couplings() in place of an inline
copy that matched it line for line.
"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.append(os.path.join(HERE, "..", "src"))
RES = os.path.join(HERE, "..", "results")
import numpy as np, pandas as pd
from free_fermion_first_law import couplings

df = pd.concat([pd.read_csv(os.path.join(RES, f)) for f in
                ("nonlocality_scan.csv", "nonlocality_confirmation.csv", "nonlocality_size_check.csv")])
df = df.drop_duplicates(subset=["N", "lam", "alpha", "l"])
df["r"] = (df.dS - df.dK) / df.dK

_cache = {}
def eps_fn(N, lam, alpha):
    key = (N, lam, alpha)
    if key not in _cache:
        J, h, v = couplings(N, lam=lam, alpha=alpha); r = np.arange(len(J))
        _cache[key] = (lambda k, J=J, r=r: 2 * np.abs(np.sum(J * (1 - np.exp(1j * k * r)))), v)
    return _cache[key]

def veff(N, lam, alpha, k, kind):
    e, v = eps_fn(N, lam, alpha)
    if kind == "phase": return e(k) / k, v
    dk = 1e-5 * k; return (e(k + dk) - e(k - dk)) / (2 * dk), v

# nearest-neighbour check: phase velocity of eps(k) = 4 sin(k/2)
assert abs(veff(1024, 0.0, np.inf, np.pi / 16, "phase")[0] - 4 * np.sin(np.pi / 32) / (np.pi / 16)) < 1e-12

variants = {"phase, k=π/ℓ": ("phase", 1.0), "group, k=π/ℓ": ("group", 1.0),
            "phase, k=π/2ℓ": ("phase", 0.5), "phase, k=2π/ℓ": ("phase", 2.0)}
rows = []
for _, x in df.iterrows():
    for name, (kind, c) in variants.items():
        ve, v = veff(int(x.N), x.lam, x.alpha, c * np.pi / x.l, kind)
        rows.append(dict(N=int(x.N), lam=x.lam, alpha=x.alpha, l=int(x.l), variant=name, r=x.r, ratio=ve / v,
                         r_new=(1 + x.r) * ve / v - 1))

pr = pd.DataFrame(rows)
b = pr[pr.lam == 0].set_index(["N", "variant", "l"])
pr["excess"] = pr.r - [b.loc[(N, vn, l), "r"] for N, vn, l in zip(pr.N, pr.variant, pr.l)]
pr["excess_new"] = pr.r_new - [b.loc[(N, vn, l), "r_new"] for N, vn, l in zip(pr.N, pr.variant, pr.l)]

if __name__ == "__main__":
    # Changed 3 Dec 2026 (review F16): the default output no longer overwrites the committed results/prism_test.csv.
    # Output goes to the path given as the first argument, else to $RESULTS_DIR/prism_test.csv, else to
    # results/rerun/prism_test.csv. Inputs are still read from the committed results/ folder. The computation is unchanged.
    out_dir = os.environ.get("RESULTS_DIR", os.path.join(RES, "rerun"))
    os.makedirs(out_dir, exist_ok=True)
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(out_dir, "prism_test.csv")
    pr.to_csv(out, index=False)
    print(f"wrote {out}: {len(pr)} rows")
