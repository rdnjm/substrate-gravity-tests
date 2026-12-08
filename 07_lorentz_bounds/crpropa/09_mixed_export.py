"""Per-species arrival spectra, arrival lnA moments and photon fluxes on a source-model grid, with and without the
lattice term, for the mixed-composition fit (10_mixed_fit.py).

    python 09_mixed_export.py --runs out --em em_tables_asym.npz --out mixed_export.npz [--grid=-6.5,...] [--quick]

Source models: Q(E0) = (E0/1 EeV)^-gamma f_cut(E0 / (Z R)), broken-exponential cutoff (Auger combined fit,
arXiv:1612.07155 Eq. 2.2), no source evolution (m = 0), gamma in GAMMAS, log10(R/V) in LOGRS.

Method (equivalent to 05_analyse.py, organised for many models): for each species, matrices over (injection bin of
E0 [QN_EDGES], arrival bin [EDGES]) of sum f, sum f lnA, sum f lnA^2 (f = run_factor, A from the arrival particle ID);
the species' own arrivals for model q are Q_q(E0 bin centre) . M, restricted to injection energies at or below the
lowest open nucleon threshold (A x E_th; fractional weight in the bin that contains it). Cooled nucleons: q_N(E') from
analysis.liv_injection times the proton-run matrix (arrivals are nucleons, lnA = 0). Photons: integral flux above
10/20/40 EeV at the three energy scales, from the species' own photons, the cooled nucleons' photons and the source
photons (analysis.source_photon_kernel), all with the survival of the given photon table.
"""
import argparse, json, os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import kit_config as C
import analysis as AN

GAMMAS = np.round(np.arange(-1.5, 2.5001, 0.5), 2)
LOGRS = np.round(np.arange(18.0, 20.4001, 0.1), 2)
OUT_LO, OUT_HI = 18.3, 20.8                       # arrival range written (log10 E/eV), 0.01 dex bins
PH_THR_EEV = (10.0, 20.0, 40.0)


def model_table(gammas=GAMMAS, logrs=LOGRS):
    out = {}
    for g in gammas:
        for r in logrs:
            out[f"bx{g:+.2f}_{r:.3f}"] = dict(gamma_g=float(g), lecut=float(r), m=0.0, cut="bexp")
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs", default="out")
    ap.add_argument("--em", default="em_tables_asym.npz")
    ap.add_argument("--out", default="mixed_export.npz")
    ap.add_argument("--grid", default=None)
    ap.add_argument("--variant", default="all")
    ap.add_argument("--quick", action="store_true", help="small model grid (tests)")
    ap.add_argument("--extra-models", default=None, help="JSON of additional source models (tests)")
    ap.add_argument("--gammas", default=None, help="lo,hi,step for gamma (default GAMMAS)")
    ap.add_argument("--logrs", default=None, help="lo,hi,step for log10(R/V) (default LOGRS)")
    a = ap.parse_args()
    t0 = time.time()
    rng_ = lambda s: np.round(np.arange(float(s.split(",")[0]), float(s.split(",")[1]) + 1e-9, float(s.split(",")[2])), 3)
    MOD = (model_table([0.0, 1.0, 2.0], [18.5, 19.0, 19.5]) if a.quick else
           model_table(rng_(a.gammas) if a.gammas else GAMMAS, rng_(a.logrs) if a.logrs else LOGRS))
    if a.extra_models:
        MOD.update(json.load(open(a.extra_models)))
    C.SOURCES.update(MOD)
    names = list(MOD)
    runs = AN.load_runs(a.runs)
    em = AN.EMTables(a.em)
    species = [s for s in C.SPECIES if (s, "near") in runs or (s, "far") in runs]
    g0 = C.LOG_A_GRID if a.grid is None else [float(x) for x in a.grid.split(",")]
    grid = [float(x) for x in g0 if np.any(np.isclose(em.la[1:], x))]
    nQ, NB = len(AN.QN_EDGES) - 1, AN.NB
    qc = 0.5 * (AN.QN_EDGES[1:] + AN.QN_EDGES[:-1])
    i0, i1 = int(round((OUT_LO - AN.LE_LO) / AN.DLE)), int(round((OUT_HI - AN.LE_LO) / AN.DLE))
    thr_cols = [(e, s) for e in PH_THR_EEV for s in C.ESCALE]          # photon E*s >= e  ->  E >= e/s
    lthr = np.array([np.log10(e * 1e18 / s) for e, s in thr_cols])

    def iq(E0):
        i = np.searchsorted(AN.QN_EDGES, np.log10(E0)) - 1
        return np.where((i >= 0) & (i < nQ), i, -1)

    def ib(x):
        i = np.floor((x - AN.LE_LO) / AN.DLE).astype(int)
        return np.where((i >= 0) & (i < NB), i, -1)

    mref = names[0]
    P = {}
    for key, r in runs.items():
        h, g, m = r["h"], r["g"], r["meta"]
        lh = np.log10(h["E"])
        lnA = np.log(AN.mass_number(h["ID"]).astype(float))
        Eo_g = g["E"] / (1 + g["z"])
        fi, fj = em.locate(np.log10(np.maximum(Eo_g, 1)), g["z"])
        P[key] = dict(meta=m, iqh=iq(h["E0"]), ibh=ib(lh), lnA=lnA, fh=AN.run_factor(h["E0"], h["X0"], m, mref),
                      iqg=iq(g["E0"]), fg=AN.run_factor(g["E0"], g["X0"], m, mref), fi=fi, fj=fj,
                      above=(np.log10(np.maximum(Eo_g, 1))[:, None] >= lthr[None, :]))
    print(f"[mixed] loaded {sorted(runs)} in {time.time() - t0:.0f} s; {len(names)} models, {len(grid)} grid points", flush=True)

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
            d = P[k]; ok = d["iqg"] >= 0
            w = d["fg"] * surv[k]
            for j in range(len(thr_cols)):
                sel = ok & d["above"][:, j]
                M[:, j] += np.bincount(d["iqg"][sel], weights=w[sel], minlength=nQ)
        return M

    keys = {sp: [k for k in P if k[0] == sp] for sp in species}
    MH = {sp: (hmat(keys[sp]), hmat(keys[sp], lambda d: d["lnA"]), hmat(keys[sp], lambda d: d["lnA"] ** 2))
          for sp in species}
    MHp = hmat(keys["p"])
    Qm = {sp: np.array([AN.Q(10 ** qc, *C.SPECIES[sp], mo) for mo in names]) for sp in species}   # (nmod, nQ)
    ct = AN.CoolTable(C.CHANNEL_VARIANTS[a.variant])
    nla = len(grid) + 1
    H = np.zeros((nla, len(names), len(species), i1 - i0), np.float32)
    H1, H2 = np.zeros_like(H), np.zeros_like(H)
    G = np.zeros((nla, len(names), len(species), len(thr_cols)), np.float32)
    lc_ph = 0.5 * (AN.PH_EDGES[1:] + AN.PH_EDGES[:-1])
    for ia, la in enumerate([None] + grid):
        surv = {k: em.survival(la, d["fi"], d["fj"], False) for k, d in P.items()}
        MGs = {sp: gmat(keys[sp], surv) for sp in species}
        MGp = MGs["p"]
        if la is not None:
            K = AN.source_photon_kernel(em, la, 0.0, False)                 # (PH, NB)
            cum = np.concatenate([np.cumsum(K[:, ::-1], axis=1)[:, ::-1], np.zeros((K.shape[0], 1))], axis=1)
            Kint = np.stack([np.array([np.interp(lt, AN.EDGES, row) for row in cum]) for lt in lthr], axis=1)
        for js, sp in enumerate(species):
            A, Z = C.SPECIES[sp]
            Mh, Mh1, Mh2 = MH[sp]
            if la is None:
                frac = np.ones(nQ)
                qN = np.zeros((len(names), nQ)); hp = None
            else:
                Emax = P[keys[sp][0]]["meta"]["Emax_eV"]
                thr = ct.thr0 * 10 ** (-0.5 * la)
                lcut = np.log10(A * thr)
                frac = np.clip((lcut - AN.QN_EDGES[:-1]) / np.diff(AN.QN_EDGES), 0.0, 1.0)
                res = [AN.liv_injection(ct, la, A, Z, mo, Emax) for mo in names]
                qN = np.array([r_[0] for r_ in res]); hp = np.array([r_[1] for r_ in res])
            Qf = Qm[sp] * frac[None, :]
            hh = Qf @ Mh + qN @ MHp
            H[ia, :, js] = hh[:, i0:i1]
            H1[ia, :, js] = (Qf @ Mh1)[:, i0:i1]
            H2[ia, :, js] = (Qf @ Mh2)[:, i0:i1]
            gg = Qf @ MGs[sp] + qN @ MGp
            if hp is not None:
                gg = gg + hp @ Kint
            G[ia, :, js] = gg
        print(f"[mixed] log_a={'LI' if la is None else f'{la:+.1f}'}  {time.time() - t0:.0f} s", flush=True)
    np.savez_compressed(a.out, H=H, H1=H1, H2=H2, G=G, log_a=np.array([np.nan] + grid), species=np.array(species),
                        models=np.array(names), gamma=np.array([MOD[n]["gamma_g"] for n in names]),
                        logR=np.array([MOD[n]["lecut"] for n in names]), edges=AN.EDGES[i0:i1 + 1],
                        ph_thr_EeV=np.array([e for e, s in thr_cols]), ph_escale=np.array([s for e, s in thr_cols]),
                        em=os.path.basename(a.em), variant=a.variant)
    print("wrote", a.out, f"{time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
