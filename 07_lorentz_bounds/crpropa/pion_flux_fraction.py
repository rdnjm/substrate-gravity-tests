"""Item 7: share of the predicted observed nucleon counts (fit bins) and of the photon integral fluxes that comes from
nucleons injected above the pion threshold (E/E_th = 4.324) and above the vc_cool2 cut-over (E/E_th = 31.6), for the
source models that shape the EPOS-LHC cascade profile (fine grid, Delta D < 3.84 of the per-grain minimum,
log a = -0.5 ... -0.2). Ratios are per species, so they do not depend on the fitted composition weights."""
import importlib.util, os, sys, time
import numpy as np, pandas as pd
KD = sys.argv[1]; sys.path.insert(0, KD)
t0 = time.time()
sp_ = importlib.util.spec_from_file_location("e17", os.path.join(KD, "17_export_from_matrices.py"))
E = importlib.util.module_from_spec(sp_); sp_.loader.exec_module(E)
import vc_cool2
vc_cool2.KERNEL, vc_cool2.PION = "nominal", "on"; E.VC = vc_cool2
AN, C = E.AN, E.C
M = np.load("matrices.npz"); ref = np.load("vc_exports/fine_models.npz")
names = [str(n) for n in ref["models"]]
for n, g, r in zip(names, ref["gamma"], ref["logR"]):
    C.SOURCES[n] = dict(gamma_g=float(g), lecut=float(r), m=0.0, cut="bexp")
species = [str(s) for s in M["species"]]; las = list(M["log_a"])
i0, i1 = int(round((E.OUT_LO - AN.LE_LO) / AN.DLE)), int(round((E.OUT_HI - AN.LE_LO) / AN.DLE))
qc = 0.5 * (AN.QN_EDGES[1:] + AN.QN_EDGES[:-1])
f = pd.read_csv("vc_variants/EPOS_fine/fits.csv"); f["k"] = f.log_a.round(1)
f = f[f.k.isin([-0.5, -0.4, -0.3, -0.2])]
rel = f[(f.D - f.groupby("k").D.transform("min")) < 3.84]
inj = E.RateInjector("rate"); thr0 = inj.thr0
print(f"injector built {time.time() - t0:.0f} s; relevant (k, model) pairs {len(rel)}", flush=True)
P_PI = vc_cool2.P_PI; P_HI = 10 ** vc_cool2.UMAX
MHp = M["MH"][species.index("p"), 0]
rows = []
for (k, mo), _ in rel.groupby(["k", "model"]):
    ia = int(np.argmin(np.abs(np.nan_to_num(np.array(las), nan=-99) - k)))
    thr = thr0 * 10 ** (-0.5 * k)
    for js, sp in enumerate(species):
        A, Z = C.SPECIES[sp]; Mh = M["MH"][js][0]; Emax = float(M["Emax"][js])
        lcut = np.log10(A * thr)
        frac = np.clip((lcut - AN.QN_EDGES[:-1]) / np.diff(AN.QN_EDGES), 0.0, 1.0)
        Qf = AN.Q(10 ** qc, A, Z, mo) * frac
        qa, ha = inj.inject(k, A, Z, [mo], Emax)
        out = dict(k=k, model=mo, species=sp)
        H = (Qf @ Mh + qa[0] @ MHp)[i0:i1]
        G = Qf @ M["MG"][ia, js] + qa[0] @ M["MG"][ia, species.index("p")] + ha[0] @ M["Kint"][ia]
        for tag, Pc in (("pion", P_PI), ("cut31", P_HI)):
            ql, hl = inj.inject(k, A, Z, [mo], min(Emax, A * Pc * thr))
            Hh = ((qa[0] - ql[0]) @ MHp)[i0:i1]
            Gh = (qa[0] - ql[0]) @ M["MG"][ia, species.index("p")] + (ha[0] - hl[0]) @ M["Kint"][ia]
            m = H > 1e-12 * H.max()
            out[f"{tag}_counts_frac_total"] = float(Hh.sum() / H.sum()) if H.sum() > 0 else np.nan
            out[f"{tag}_counts_frac_maxbin"] = float(np.max(Hh[m] / H[m])) if m.any() else np.nan
            out[f"{tag}_photon_frac_max"] = float(np.max(np.where(G > 0, Gh / np.where(G > 0, G, 1), 0)))
            for j in range(len(G)):
                out[f"{tag}_ph{j}_frac"] = float(Gh[j] / G[j]) if G[j] > 0 else np.nan
                out[f"G{j}"] = float(G[j])
        rows.append(out)
R = pd.DataFrame(rows); R.to_csv("chk2/pion_flux_fraction.csv", index=False)
cols = [c for c in R.columns if c.endswith(("_total", "_maxbin", "_max"))]
print(R.groupby("species")[cols].max().to_string())
print("overall max:", R[cols].max().to_dict())
print("ph_thr_EeV", M["ph_thr_EeV"], "ph_escale", M["ph_escale"])
print(f"done {time.time() - t0:.0f} s")
