#!/usr/bin/env python3
"""Sky-mixed export for an anisotropic (cubic) lattice in the straight-line limit (13 Dec 2026).

For momentum along the unit vector n the nearest-neighbour dispersion is
    E^2 = p^2 - (a^2 p^4 / 12) F(n),   F(n) = n_x^4 + n_y^4 + n_z^4  in [1/3, 1].
All products of an ultra-high-energy emission or interaction are collinear to ~m/E ~ 1e-10 rad, so they share F(n), and
the whole calculation for direction n equals the axial calculation at the effective grain size a*sqrt(F):
    log_a_eff = log_a + s,   s = 0.5*log10(F)  in [-0.2386, 0].
If every particle keeps its direction from source to Earth (straight-line limit), the all-sky observables are the
weighted mixture  H_sky(log_a) = sum_j w_j H(log_a + s_j)  over the distribution of s on the (exposure-weighted) sky.
All exported arrays (H, H1, H2, G) are linear in the injected flux, so the mixture is exact up to the s discretisation.
The axial analysis (all w at s = 0) is the opposite, fully scrambled limit.

    python 19_export_sky.py --matrices matrices.npz --models-from fine_models.npz --weights results_aniso/F_weights.csv \
        --cols iso,th60_min,th60_max,axial --targets -1.2,0.5 --out-prefix vc_exports/export_sky_fine [--cool full3 ...]

Writes one export per weight column (<out-prefix>_<col>.npz) in the format of 17_export_from_matrices.py, with the LI
entry and the target log_a values. s is discretised on nodes s_j = -0.24 + 0.02 j (j = 0..12); the weights of the
input histogram are split linearly between neighbouring nodes. The photon matrices MG and Kint are interpolated
linearly in log_a between the 0.1-dex matrix grid. Column 'axial' (all weight at s = 0) reproduces 17's export.
"""
import argparse, importlib.util, os, sys, time
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
_s = importlib.util.spec_from_file_location("exp17", os.path.join(HERE, "17_export_from_matrices.py"))
E17 = importlib.util.module_from_spec(_s); _s.loader.exec_module(E17)
C, AN = E17.C, E17.AN

S_NODES = np.round(-0.24 + 0.02 * np.arange(13), 4)


def node_weights(s, w):
    """Split histogram weights at s (<= 0) linearly between the nodes S_NODES."""
    out = np.zeros(len(S_NODES))
    x = (np.clip(s, S_NODES[0], S_NODES[-1]) - S_NODES[0]) / 0.02
    j = np.minimum(np.floor(x).astype(int), len(S_NODES) - 2); t = x - j
    np.add.at(out, j, w * (1 - t)); np.add.at(out, j + 1, w * t)
    return out / out.sum()


def interp_mat(Marr, mla, la):
    """Linear interpolation of a per-log_a matrix stack in log_a (LI entry excluded)."""
    ok = ~np.isnan(mla); x = mla[ok]; idx = np.where(ok)[0]
    k = int(np.clip(np.searchsorted(x, la) - 1, 0, len(x) - 2)); t = (la - x[k]) / (x[k + 1] - x[k])
    assert -1e-9 <= t <= 1 + 1e-9, (la, x[k], x[k + 1])
    return (1 - t) * Marr[idx[k]] + t * Marr[idx[k + 1]]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--matrices", required=True); ap.add_argument("--models-from", required=True)
    ap.add_argument("--weights", required=True); ap.add_argument("--cols", default="iso,axial")
    ap.add_argument("--targets", default="-1.2,0.5", help="lo,hi of target log_a (0.1-dex grid)")
    ap.add_argument("--out-prefix", required=True)
    ap.add_argument("--cool", default="full3", choices=["full3"])
    ap.add_argument("--inel", default="on"); ap.add_argument("--inel-z", default="nominal"); ap.add_argument("--inel-scale", type=float, default=1.0)
    ap.add_argument("--pion", default="on"); ap.add_argument("--pi0-share", type=float, default=None)
    a = ap.parse_args(); t0 = time.time()
    M = np.load(a.matrices); ref = np.load(a.models_from)
    names = [str(n) for n in ref["models"]]
    for n, g, r in zip(names, ref["gamma"], ref["logR"]):
        C.SOURCES[n] = dict(gamma_g=float(g), lecut=float(r), m=0.0, cut="bexp")
    species = [str(s) for s in M["species"]]; mla = np.array(M["log_a"], float)
    nQ = len(AN.QN_EDGES) - 1; qc = 0.5 * (AN.QN_EDGES[1:] + AN.QN_EDGES[:-1])
    i0, i1 = int(round((E17.OUT_LO - AN.LE_LO) / AN.DLE)), int(round((E17.OUT_HI - AN.LE_LO) / AN.DLE))
    Qm = {sp: np.array([AN.Q(10 ** qc, *C.SPECIES[sp], mo) for mo in names]) for sp in species}
    import vc_cool3 as VC
    VC.INEL, VC.PION, VC.ZMODEL, VC.INEL_SCALE = a.inel, a.pion, a.inel_z, a.inel_scale
    E17.VC = VC
    inj = E17.RateInjector("rate", None if a.pi0_share is None else dict(pi0_share=a.pi0_share), sachs=False, full3=True)
    thr0 = inj.thr0
    MHp = M["MH"][species.index("p"), 0]

    def compute(la):
        H = np.zeros((len(names), len(species), i1 - i0)); H1, H2 = np.zeros_like(H), np.zeros_like(H)
        G = np.zeros((len(names), len(species), M["MG"].shape[-1]))
        li = np.isnan(la)
        MGla = M["MG"][0] if li else interp_mat(M["MG"], mla, la)
        Kla = None if li else interp_mat(M["Kint"], mla, la)
        for js, sp in enumerate(species):
            A, Z = C.SPECIES[sp]; Mh, Mh1, Mh2 = M["MH"][js]
            if li:
                frac = np.ones(nQ); qN = np.zeros((len(names), nQ)); hp = None
            else:
                lcut = np.log10(A * thr0 * 10 ** (-0.5 * la))
                frac = np.clip((lcut - AN.QN_EDGES[:-1]) / np.diff(AN.QN_EDGES), 0.0, 1.0)
                qN, hp = inj.inject(la, A, Z, names, M["Emax"][js])
            Qf = Qm[sp] * frac[None, :]
            H[:, js] = (Qf @ Mh + qN @ MHp)[:, i0:i1]
            H1[:, js] = (Qf @ Mh1)[:, i0:i1]; H2[:, js] = (Qf @ Mh2)[:, i0:i1]
            gg = Qf @ MGla[js] + qN @ MGla[species.index("p")]
            if hp is not None:
                gg = gg + hp @ Kla
            G[:, js] = gg
        return H, H1, H2, G

    wt = pd.read_csv(a.weights); cols = a.cols.split(",")
    NW = {}
    for c in cols:
        NW[c] = np.eye(len(S_NODES))[-1] if c == "axial" else node_weights(wt.s_centre.values, wt[c].values)
    lo, hi = map(float, a.targets.split(","))
    targets = np.round(np.arange(lo, hi + 1e-9, 0.1), 2)
    shape = (len(targets) + 1, len(names), len(species), i1 - i0)
    out = {c: dict(H=np.zeros(shape, np.float32), H1=np.zeros(shape, np.float32), H2=np.zeros(shape, np.float32),
                   G=np.zeros((len(targets) + 1, len(names), len(species), M["MG"].shape[-1]), np.float32)) for c in cols}
    Hli = compute(np.nan)
    for c in cols:
        for k, arr in zip(("H", "H1", "H2", "G"), Hli):
            out[c][k][0] = arr
    need = sorted({round(t + s, 2) for t in targets for s in S_NODES})
    for n_, lp in enumerate(need):
        arrs = compute(lp)
        for it, t in enumerate(targets):
            j = np.where(np.abs(np.round(lp - t, 2) - S_NODES) < 1e-6)[0]
            if len(j) == 0:
                continue
            for c in cols:
                w = NW[c][j[0]]
                if w == 0:
                    continue
                for k, arr in zip(("H", "H1", "H2", "G"), arrs):
                    out[c][k][it + 1] += (w * arr).astype(np.float32)
        print(f"[export-sky] log_a'={lp:+.2f} ({n_ + 1}/{len(need)})  {time.time() - t0:.0f} s", flush=True)
    las = np.concatenate([[np.nan], targets])
    for c in cols:
        fn = f"{a.out_prefix}_{c}.npz"
        np.savez_compressed(fn, **out[c], log_a=las, species=np.array(species), models=np.array(names), gamma=ref["gamma"], logR=ref["logR"],
                            edges=AN.EDGES[i0:i1 + 1], ph_thr_EeV=M["ph_thr_EeV"], ph_escale=M["ph_escale"], em=str(M["em"]),
                            variant=f"all/full3/pion={a.pion}/inel={a.inel}/z={a.inel_z}/scale={a.inel_scale:g}/sky={c}",
                            s_nodes=S_NODES, node_weights=NW[c])
        print("wrote", fn, f"{time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
