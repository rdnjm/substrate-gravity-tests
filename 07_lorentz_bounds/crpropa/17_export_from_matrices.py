#!/usr/bin/env python3
"""Rebuild the mixed-fit export from the saved propagation matrices with a chosen cooling prescription (7 Dec 2026).

    python 17_export_from_matrices.py --matrices matrices.npz --models-from mixed_export_asym.npz --cool rate --out export_rate.npz

--cool ystar      fixed fraction y* per emission (analysis.CoolTable + analysis.liv_injection: the original code path)
--cool rate       photon fractions drawn from dGamma/dy (vc_cool.build('rate')); pion emission above its threshold unchanged
--cool threshold  nucleon keeps exactly E_th, the rest goes to one photon (extreme bracket)
Same arithmetic as 09_mixed_export.py after the CRPropa events have been reduced to matrices (16_export_matrices.py).
"""
import argparse, os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import kit_config as C
import analysis as AN
import vc_cool as VC

OUT_LO, OUT_HI = 18.3, 20.8


class RateInjector:
    """liv_injection for cascade tables: same normalisation as analysis.liv_injection."""

    def __init__(self, mode, flags=None, sachs=False, full3=False):
        if full3:                                  # Sachs elastic + inelastic + pion (vc_cool3), p and n tables mixed by Z/A
            VC.NUC = "p"; self.tb = VC.build(mode)
            VC.NUC = "n"; self.tb_n = VC.build(mode)
        elif sachs:                                  # elastic Sachs kernels: separate proton and neutron tables, mixed by Z/A
            VC.VC.SACHS = "p"; self.tb = VC.build(mode)
            VC.VC.SACHS = "n"; self.tb_n = VC.build(mode)
            VC.VC.SACHS = None
        else:
            self.tb = VC.build(mode); self.tb_n = None
        self.flags = flags
        self.lg = np.round(np.arange(18.8, 27.0 + 1e-9, 0.001), 6); self.d = 0.001
        self.thr0 = 10 ** VC.LTH
        nU = len(VC.UG); W = np.zeros((len(self.lg), nU)); pk, ple, pw = [], [], []
        for k, lg in enumerate(self.lg):
            if lg <= VC.LTH:
                continue
            if mode == "threshold":
                u = np.log10(10 ** lg / self.thr0); ph = []
            else:
                ph, _, u = VC.landing(lg, self.flags)
            for le, w in ph:
                pk.append(k); ple.append(le); pw.append(w)
            u = min(max(u, 0.0), VC.UG[-1])
            if mode == "threshold" and u > VC.UG[-1] - 1e-12 and np.log10(10 ** lg / self.thr0) > VC.UG[-1]:
                self.extra = True
            x = u / VC.DU; j = min(int(np.floor(x)), nU - 2); t = x - j
            W[k, j] += 1 - t; W[k, j + 1] += t
        self.W, self.pk, self.ple, self.pw = W, np.array(pk, int), np.array(ple), np.array(pw)
        self.mode = mode
        self.fc = 0.5 * (VC.FB[1:] + VC.FB[:-1]); self.pc = 0.5 * (VC.PB[1:] + VC.PB[:-1])
        if mode == "threshold":       # above UPI the table cannot hold E - E_th; do these points exactly
            self.hi = np.where(np.log10(10 ** self.lg / self.thr0) > VC.UG[-1])[0]
            self.W[self.hi] = 0.0
        else:
            self.hi = np.array([], int)

    def inject(self, log_a, A, Z, models, Emax):
        s = -0.5 * log_a; thr = self.thr0 * 10 ** s
        e = 10 ** (self.lg + s); de = e * np.log(10) * self.d
        sel = (e > thr) & (A * e <= Emax)
        nN = np.array([np.where(sel, A * AN.Q(A * e, A, Z, mo) * A * de, 0.0) for mo in models])   # (nmod, nlg)
        au = nN @ self.W                                                                        # (nmod, nU)
        if self.tb_n is None:
            Tm, Sm = self.tb["T"], self.tb["S"]
        else:
            fz = Z / A; Tm = fz * self.tb["T"] + (1 - fz) * self.tb_n["T"]; Sm = fz * self.tb["S"] + (1 - fz) * self.tb_n["S"]
        fin = au @ Tm; pho = au @ Sm
        hq = np.stack([np.histogram(self.fc + VC.LTH + s, bins=AN.QN_EDGES, weights=f)[0] for f in fin])
        hp = np.stack([np.histogram(self.pc + VC.LTH + s, bins=AN.PH_EDGES, weights=p)[0] for p in pho])
        if self.pk.size:
            hp += np.stack([np.histogram(self.ple + s, bins=AN.PH_EDGES, weights=n[self.pk] * self.pw)[0] for n in nN])
        if self.hi.size:                                                                         # threshold mode, far above
            lgh = self.lg[self.hi] + s
            hq += np.stack([np.histogram(np.full(self.hi.size, np.log10(thr) - 1e-9), bins=AN.QN_EDGES, weights=n[self.hi])[0] for n in nN])
            hp += np.stack([np.histogram(np.log10(10 ** lgh - thr), bins=AN.PH_EDGES, weights=n[self.hi])[0] for n in nN])
        return hq / np.diff(10 ** AN.QN_EDGES)[None, :], hp


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--matrices", required=True); ap.add_argument("--models-from", required=True)
    ap.add_argument("--cool", default="rate", choices=["ystar", "rate", "threshold", "full", "full3"]); ap.add_argument("--out", required=True)
    ap.add_argument("--kernel", default="nominal", choices=["nominal", "pointlike", "dipole4", "sachs"],
                    help="emission form factor for --cool rate: dipole G_D^2 (nominal), none (pointlike), G_D^4 (dipole4)")
    ap.add_argument("--pion", default="on", choices=["on", "off"], help="--cool full: competing pion emission (vc_cool2)")
    ap.add_argument("--inel", default="on", choices=["on", "off"], help="--cool full3: inelastic N -> X gamma (vc_inel)")
    ap.add_argument("--inel-z", default="nominal", choices=["nominal", "hard", "soft", "min"], help="--cool full3: leading-nucleon fraction model")
    ap.add_argument("--pi0-all", type=float, default=None, help="--cool full3: pi0 share in both the inelastic and the pion channel")
    ap.add_argument("--npi", type=int, default=1, help="--cool full3: number of pions sharing the inelastic pion energy")
    ap.add_argument("--inel-scale", type=float, default=1.0, help="--cool full3: multiplier on the inelastic rate")
    ap.add_argument("--pi0-share", type=float, default=None, help="share of pion energy to pi0 -> 2 gamma (default liv_physics 1/3)")
    global VC
    a = ap.parse_args(); t0 = time.time()
    M = np.load(a.matrices); ref = np.load(a.models_from)
    names = [str(n) for n in ref["models"]]
    for n, g, r in zip(names, ref["gamma"], ref["logR"]):
        C.SOURCES[n] = dict(gamma_g=float(g), lecut=float(r), m=0.0, cut="bexp")
    species = [str(s) for s in M["species"]]; las = list(M["log_a"])
    nQ = len(AN.QN_EDGES) - 1
    qc = 0.5 * (AN.QN_EDGES[1:] + AN.QN_EDGES[:-1])
    i0, i1 = int(round((OUT_LO - AN.LE_LO) / AN.DLE)), int(round((OUT_HI - AN.LE_LO) / AN.DLE))
    Qm = {sp: np.array([AN.Q(10 ** qc, *C.SPECIES[sp], mo) for mo in names]) for sp in species}
    if a.cool == "ystar":
        ct = AN.CoolTable(C.CHANNEL_VARIANTS["all"]); inj = None; thr0 = ct.thr0
    else:
        if a.cool == "full3":                         # Sachs elastic + inelastic N -> X gamma + pion (vc_cool3.py)
            import vc_cool3 as VC
            VC.INEL, VC.PION, VC.ZMODEL, VC.INEL_SCALE = a.inel, a.pion, a.inel_z, a.inel_scale
            VC.PI0, VC.NPI = a.pi0_all, a.npi
        elif a.cool == "full":                        # competing gamma + pion channels (vc_cool2.py)
            import vc_cool2 as VC
            VC.KERNEL, VC.PION = ("nominal" if a.kernel == "sachs" else a.kernel), a.pion   # sachs: photon channel only
        elif a.kernel != "nominal":                   # kernel-shape test (18_vc_checks.py item D)
            _g = VC.VR.GD2; VC.VR.GD2 = (lambda t: 1.0) if a.kernel == "pointlike" else (lambda t, _g=_g: _g(t) ** 2)
        assert a.kernel != "sachs" or a.cool == "full", "--kernel sachs needs --cool full"
        inj = RateInjector("rate" if a.cool in ("full", "full3") else a.cool, None if a.pi0_share is None else dict(pi0_share=a.pi0_share),
                           sachs=(a.kernel == "sachs"), full3=(a.cool == "full3")); thr0 = inj.thr0
    MHp = M["MH"][species.index("p"), 0]
    H = np.zeros((len(las), len(names), len(species), i1 - i0), np.float32); H1, H2 = np.zeros_like(H), np.zeros_like(H)
    G = np.zeros((len(las), len(names), len(species), M["MG"].shape[-1]), np.float32)
    for ia, la in enumerate(las):
        li = np.isnan(la)
        for js, sp in enumerate(species):
            A, Z = C.SPECIES[sp]; Mh, Mh1, Mh2 = M["MH"][js]
            if li:
                frac = np.ones(nQ); qN = np.zeros((len(names), nQ)); hp = None
            else:
                lcut = np.log10(A * thr0 * 10 ** (-0.5 * la))
                frac = np.clip((lcut - AN.QN_EDGES[:-1]) / np.diff(AN.QN_EDGES), 0.0, 1.0)
                if inj is None:
                    res = [AN.liv_injection(ct, la, A, Z, mo, M["Emax"][js]) for mo in names]
                    qN = np.array([r_[0] for r_ in res]); hp = np.array([r_[1] for r_ in res])
                else:
                    qN, hp = inj.inject(la, A, Z, names, M["Emax"][js])
            Qf = Qm[sp] * frac[None, :]
            H[ia, :, js] = (Qf @ Mh + qN @ MHp)[:, i0:i1]
            H1[ia, :, js] = (Qf @ Mh1)[:, i0:i1]; H2[ia, :, js] = (Qf @ Mh2)[:, i0:i1]
            gg = Qf @ M["MG"][ia, js] + qN @ M["MG"][ia, species.index("p")]
            if hp is not None:
                gg = gg + hp @ M["Kint"][ia]
            G[ia, :, js] = gg
        print(f"[export-{a.cool}] log_a={'LI' if li else f'{la:+.1f}'}  {time.time() - t0:.0f} s", flush=True)
    np.savez_compressed(a.out, H=H, H1=H1, H2=H2, G=G, log_a=np.array(las), species=np.array(species), models=np.array(names),
                        gamma=ref["gamma"], logR=ref["logR"], edges=AN.EDGES[i0:i1 + 1], ph_thr_EeV=M["ph_thr_EeV"],
                        ph_escale=M["ph_escale"], em=str(M["em"]), variant=f"all/{a.cool}" + ("" if a.kernel == "nominal" else f"/{a.kernel}") + (f"/pion={a.pion}" if a.cool in ("full", "full3") else "") + (f"/inel={a.inel}/z={a.inel_z}/scale={a.inel_scale:g}" + ("" if a.pi0_all is None else f"/pi0all={a.pi0_all:g}") + ("" if a.npi == 1 else f"/npi={a.npi}") if a.cool == "full3" else "") + ("" if a.pi0_share is None else f"/pi0={a.pi0_share:g}"))
    print("wrote", a.out, f"{time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
