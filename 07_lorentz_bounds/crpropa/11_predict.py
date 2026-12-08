"""Best-fit predictions (spectrum counts per species, <Xmax>, sigma(Xmax), <lnA>) for selected profile points.

    python 11_predict.py --fits fits_union.csv --las nan,-0.5,-0.4,0.0 --fine mixed_export_asym_fine_sl.npz
                         --coarse mixed_export_asym.npz --hadronic EPOS-LHC --out predictions.npz
fits_union.csv: rows of 10_mixed_fit.py fits.csv with a column 'grid' (fine|coarse); for each requested log_a the
row with minimum D is refitted (deterministic) and its predictions written.
"""
import argparse, importlib.util, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd

spec = importlib.util.spec_from_file_location("mfit", os.path.join(os.path.dirname(os.path.abspath(__file__)), "10_mixed_fit.py"))
MF = importlib.util.module_from_spec(spec); spec.loader.exec_module(MF)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fits", required=True)
    ap.add_argument("--las", default="nan,-0.5,-0.4,0.0")
    ap.add_argument("--fine", required=True)
    ap.add_argument("--coarse", required=True)
    ap.add_argument("--hadronic", default="EPOS-LHC")
    ap.add_argument("--lo", type=float, default=18.7)
    ap.add_argument("--out", default="predictions.npz")
    a = ap.parse_args()
    F = pd.read_csv(a.fits)
    d = MF.load_data(a.lo); pr = MF.par(a.hadronic)
    out = {}
    for tok in a.las.split(","):
        la = float(tok)
        g = F[F.log_a.isna()] if np.isnan(la) else F[np.isclose(F.log_a, la)]
        r = g.loc[g.D.idxmin()]
        X = MF.load_export(a.fine if r.grid == "fine" else a.coarse)
        ia = 0 if np.isnan(la) else int(np.where(np.isclose(X["log_a"], la))[0][0])
        im = list(X["models"]).index(r.model); s = float(r.escale)
        Ft = MF.Fitter(X, d, pr)
        B, C0, C1, C2 = Ft.binned(ia, s)
        cols = [int(np.where(np.isclose(X["ph_thr_EeV"], e) & np.isclose(X["ph_escale"], s))[0][0]) for e in (10, 20, 40)]
        G = X["G"][ia][:, :, cols].astype(float); xp = Ft.xmax_pars(s)
        res = Ft.fit_one(B[im], C0[im], C1[im], C2[im], G[im], xp, s)
        D, parts = Ft.objective(res.x, B[im], C0[im], C1[im], C2[im], G[im], xp, s)
        n = np.exp(res.x)
        c0 = n @ C0[im]; m1 = (n @ C1[im]) / c0; m2 = (n @ C2[im]) / c0
        Xp, fE, s2p, aa, b = xp
        tag = "LI" if np.isnan(la) else f"{la:+.1f}"
        out[f"{tag}|mu_species"] = n[:, None] * B[im]
        out[f"{tag}|Xmax"] = Xp + fE * m1
        out[f"{tag}|sigma"] = np.sqrt(s2p * (1 + aa * m1 + b * m2) + fE ** 2 * np.maximum(m2 - m1 ** 2, 0))
        out[f"{tag}|lnA"] = m1
        out[f"{tag}|info"] = np.array([r.model, r.grid, str(s), f"{D:.3f}", f"{float(r.D):.3f}"])
        print(tag, r.model, r.grid, s, round(D, 3), "(table", round(float(r.D), 3), ")")
    out["cJ"], out["NJ"] = d["cJ"], d["NJ"]
    xm = d["xm"]
    out["xm_lgE"], out["xm_X"], out["xm_Xerr"] = xm.lgE_mean.values, xm.Xmax.values, xm.Xmax_stat.values
    out["xm_S"], out["xm_Serr"] = xm.sigma.values, xm.sigma_stat.values
    out["species"] = X["species"]
    np.savez(a.out, **out)


if __name__ == "__main__":
    main()
