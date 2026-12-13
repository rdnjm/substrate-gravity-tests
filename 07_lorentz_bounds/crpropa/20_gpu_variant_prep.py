#!/usr/bin/env python3
"""Build the GPU fit tables (combos.npz / combos.csv) for one export pair, for a real-data refit with
14_gpu_fit.py bench-real (13 Dec 2026, review round 3).

    python 20_gpu_variant_prep.py --fine export_X_fine.npz --coarse export_X_coarse.npz --out combos_X [--fits fits_union_EPOS.csv.gz]

Same as `12_toys.py prep --dmax 1e9` (all source-model x energy-scale x grain-size combinations of the EPOS-LHC fit
grid), except that the grain-size grid is restricted to the values present in both exports, so that exports on a
sub-range (e.g. 19_export_sky.py, log_a in [-1.2, 0.5]) can be used. The D_real column of combos.csv then holds the
CPU deviance of the *main* prescription and is only a reference; the variant's own profile is min(D_gpu) per log_a.
"""
import argparse, importlib.util, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
_s = importlib.util.spec_from_file_location("toys12", os.path.join(HERE, "12_toys.py"))
TY = importlib.util.module_from_spec(_s); _s.loader.exec_module(TY)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fine", required=True); ap.add_argument("--coarse", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--fits", default=os.path.join(HERE, "results_mixed", "fits_union_EPOS.csv.gz"))
    a = ap.parse_args()
    ks = [set(TY.key(x) for x in np.load(p)["log_a"]) for p in (a.fine, a.coarse)]
    common = ks[0] & ks[1]
    TY.GRID = [g for g in TY.GRID if TY.key(g) in common]
    print(f"[prep] grain sizes: {len(TY.GRID)} ({min(k for k in common if k > -99):+.1f} .. {max(common):+.1f} and LI)", flush=True)
    TY.prep(argparse.Namespace(fine=a.fine, coarse=a.coarse, out=a.out, fits=a.fits, dmax=1e9))


if __name__ == "__main__":
    main()
