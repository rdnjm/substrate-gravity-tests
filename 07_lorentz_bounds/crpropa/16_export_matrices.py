#!/usr/bin/env python3
"""Save the cooling-independent pieces of 09_mixed_export.py (7 Dec 2026).

    cd ~/crpropa_kit && python 16_export_matrices.py --runs out --em em_tables_asym.npz --out matrices.npz

Same code path as 09_mixed_export.py up to the point where the cooling table enters. Saved, for every species:
  MH  (3, nQ, NB): sum f, sum f lnA, sum f lnA^2 over (injection bin E0 on QN_EDGES, arrival bin on EDGES)
  MG  (nla, nQ, 9): photon counts above 10/20/40 EeV x 3 energy scales, with the photon survival of each grain size
and per grain size the source-photon kernel integrated above the same thresholds, Kint (nla, nPH, 9).
17_export_from_matrices.py combines these with any source model and any cooling table.
"""
import argparse, os, sys, time
sys.path.insert(0, os.getcwd()); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import kit_config as C
import analysis as AN

PH_THR_EEV = (10.0, 20.0, 40.0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs", default="out"); ap.add_argument("--em", default="em_tables_asym.npz")
    ap.add_argument("--out", default="matrices.npz")
    ap.add_argument("--grid", default=",".join(f"{x:.1f}" for x in np.arange(-2.0, 1.5001, 0.1)))
    a = ap.parse_args(); t0 = time.time()
    runs = AN.load_runs(a.runs); em = AN.EMTables(a.em)
    species = [s for s in C.SPECIES if (s, "near") in runs or (s, "far") in runs]
    grid = [float(x) for x in a.grid.split(",") if np.any(np.isclose(em.la[1:], float(x)))]
    nQ, NB = len(AN.QN_EDGES) - 1, AN.NB
    thr_cols = [(e, s) for e in PH_THR_EEV for s in C.ESCALE]
    lthr = np.array([np.log10(e * 1e18 / s) for e, s in thr_cols])
    iq = lambda E0: (lambda i: np.where((i >= 0) & (i < nQ), i, -1))(np.searchsorted(AN.QN_EDGES, np.log10(E0)) - 1)
    ib = lambda x: (lambda i: np.where((i >= 0) & (i < NB), i, -1))(np.floor((x - AN.LE_LO) / AN.DLE).astype(int))
    mref = "bx+0.00_18.500"
    C.SOURCES[mref] = dict(gamma_g=0.0, lecut=18.5, m=0.0, cut="bexp")     # reference model: as 09 (only its m matters)
    P = {}
    for key, r in runs.items():
        h, g, m = r["h"], r["g"], r["meta"]
        lnA = np.log(AN.mass_number(h["ID"]).astype(float))
        Eo_g = g["E"] / (1 + g["z"])
        fi, fj = em.locate(np.log10(np.maximum(Eo_g, 1)), g["z"])
        P[key] = dict(meta=m, iqh=iq(h["E0"]), ibh=ib(np.log10(h["E"])), lnA=lnA, fh=AN.run_factor(h["E0"], h["X0"], m, mref),
                      iqg=iq(g["E0"]), fg=AN.run_factor(g["E0"], g["X0"], m, mref), fi=fi, fj=fj,
                      above=(np.log10(np.maximum(Eo_g, 1))[:, None] >= lthr[None, :]))
    print(f"[matrices] loaded {sorted(runs)} in {time.time() - t0:.0f} s; {len(grid)} grid points", flush=True)

    def hmat(keys, w_extra=None):
        M = np.zeros((nQ, NB))
        for k in keys:
            d = P[k]; ok = (d["iqh"] >= 0) & (d["ibh"] >= 0)
            w = d["fh"] if w_extra is None else d["fh"] * w_extra(d)
            M += np.bincount(d["iqh"][ok] * NB + d["ibh"][ok], weights=w[ok], minlength=nQ * NB).reshape(nQ, NB)
        return M

    def gmat(keys, surv):
        M = np.zeros((nQ, len(thr_cols)))
        for k in keys:
            d = P[k]; ok = d["iqg"] >= 0; w = d["fg"] * surv[k]
            for j in range(len(thr_cols)):
                sel = ok & d["above"][:, j]
                M[:, j] += np.bincount(d["iqg"][sel], weights=w[sel], minlength=nQ)
        return M

    keys = {sp: [k for k in P if k[0] == sp] for sp in species}
    MH = np.stack([np.stack([hmat(keys[sp]), hmat(keys[sp], lambda d: d["lnA"]), hmat(keys[sp], lambda d: d["lnA"] ** 2)]) for sp in species])
    las = [None] + grid
    MG = np.zeros((len(las), len(species), nQ, len(thr_cols)))
    Kint = np.zeros((len(las), len(AN.PH_EDGES) - 1, len(thr_cols)))
    for ia, la in enumerate(las):
        surv = {k: em.survival(la, d["fi"], d["fj"], False) for k, d in P.items()}
        for js, sp in enumerate(species):
            MG[ia, js] = gmat(keys[sp], surv)
        if la is not None:
            K = AN.source_photon_kernel(em, la, 0.0, False)
            cum = np.concatenate([np.cumsum(K[:, ::-1], axis=1)[:, ::-1], np.zeros((K.shape[0], 1))], axis=1)
            Kint[ia] = np.stack([np.array([np.interp(lt, AN.EDGES, row) for row in cum]) for lt in lthr], axis=1)
        print(f"[matrices] log_a={'LI' if la is None else f'{la:+.1f}'}  {time.time() - t0:.0f} s", flush=True)
    Emax = np.array([P[keys[sp][0]]["meta"]["Emax_eV"] for sp in species])
    np.savez_compressed(a.out, MH=MH, MG=MG, Kint=Kint, log_a=np.array([np.nan] + grid), species=np.array(species), Emax=Emax,
                        QN_EDGES=AN.QN_EDGES, EDGES=AN.EDGES, PH_EDGES=AN.PH_EDGES, lthr=lthr,
                        ph_thr_EeV=np.array([e for e, s in thr_cols]), ph_escale=np.array([s for e, s in thr_cols]),
                        em=os.path.basename(a.em))
    print("wrote", a.out, f"{time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
