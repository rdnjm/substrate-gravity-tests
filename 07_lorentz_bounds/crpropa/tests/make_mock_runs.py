"""Mock CRPropa outputs in the exact TextOutput format, to test the analysis pipeline without CRPropa.
TOY PHYSICS ONLY (continuous losses with an ad hoc photopion term; nuclei = A independent protons).
Numbers produced from these files carry no physical meaning.

    python tests/make_mock_runs.py --outdir mock_out --n 20000
"""
import argparse, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np
import kit_config as C
import cosmo

HDR_H = "#\tD\tID\tE\tID0\tE0\tX0\n# D             Trajectory length [1 Mpc]\n# ID/ID0/ID1    Particle type (PDG MC numbering scheme)\n# E/E0/E1       Energy [1 EeV]\n# X/X0/X1...    Position [1 Mpc]\n#\n"
HDR_G = "#\tD\tz\tID\tE\tX\tID0\tE0\tX0\n# D             Trajectory length [1 Mpc]\n# z             Redshift\n# ID/ID0/ID1    Particle type (PDG MC numbering scheme)\n# E/E0/E1       Energy [1 EeV]\n# X/X0/X1...    Position [1 Mpc]\n#\n"


def loss_rate(E):            # 1/Mpc, toy
    return 1 / 4000.0 + (1 / 15.0) * np.exp(-(6e19 / E) ** 2)


def propagate(E0, D, rng, nstep=200):
    E = E0.copy()
    dx = D / nstep
    ph_E, ph_x = [], []
    for k in range(nstep):
        x = D - (k + 0.5) * dx
        pion = (1 / 15.0) * np.exp(-(6e19 / E) ** 2) * dx
        emit = rng.random(E.size) < np.minimum(pion * 0.5, 1)
        ph_E.append(np.where(emit, 0.1 * E, 0)); ph_x.append(np.where(emit, x, 0))
        E = E * np.exp(-loss_rate(E) * dx)
    z = cosmo.z_of_dc(D)
    return E / (1 + z), np.array(ph_E).T, np.array(ph_x).T


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", default="mock_out")
    ap.add_argument("--n", type=int, default=20000)
    ap.add_argument("--lossless", action="store_true", help="E_obs = (E0/A)/(1+z) per nucleon, no photons")
    ap.add_argument("--species", default=",".join(C.SPECIES))
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    rng = np.random.default_rng(1)
    for sp, (A, Z) in C.SPECIES.items():
        if sp not in a.species.split(","):
            continue
        for r, (dmin, dmax) in C.RANGES.items():
            dmax = float(cosmo.dc_of_z(C.Z_MAX)) if dmax is None else dmax
            Lmin, Lmax = float(cosmo.lt_of_dc(dmin)), float(cosmo.lt_of_dc(dmax))
            Emin, Emax = C.E_MIN_EV, Z * 10 ** C.LOG_EMAX_PER_Z
            E0 = np.exp(rng.uniform(np.log(Emin), np.log(Emax), a.n))
            D = cosmo.dc_of_z(cosmo.z_of_lt(rng.uniform(Lmin, Lmax, a.n)))
            if a.lossless:
                Ee = np.repeat(E0 / A, A) / (1 + cosmo.z_of_dc(np.repeat(D, A)))
                phE = np.zeros((Ee.size, 1)); phx = np.zeros((Ee.size, 1))
            else:
                Ee, phE, phx = propagate(np.repeat(E0 / A, A), np.repeat(D, A), rng)
            src = np.repeat(np.arange(a.n), A)
            ok = Ee >= C.E_MIN_EV
            pre = os.path.join(a.outdir, f"{sp}_{r}_c000")
            with open(pre + "_hadrons.txt", "w") as fh:
                fh.write(HDR_H)
                for i in np.where(ok)[0]:
                    j = src[i]
                    fh.write(f"{D[j]:.6g}\t1000010010\t{Ee[i] / 1e18:.6g}\t{1000000000 + Z * 10000 + A * 10}\t{E0[j] / 1e18:.6g}\t{D[j]:.6g}\n")
            with open(pre + "_photons.txt", "w") as fh:
                fh.write(HDR_G)
                ii, kk = np.nonzero(phE > 1e18)
                for i, k in zip(ii, kk):
                    j = src[i]; x = phx[i, k]
                    fh.write(f"0\t{cosmo.z_of_dc(x):.6g}\t22\t{phE[i, k] / 1e18:.6g}\t{x:.6g}\t{1000000000 + Z * 10000 + A * 10}\t{E0[j] / 1e18:.6g}\t{D[j]:.6g}\n")
            meta = dict(species=sp, A=A, Z=Z, range=r, Dmin_Mpc=dmin, Dmax_Mpc=dmax, Lmin_Mpc=Lmin, Lmax_Mpc=Lmax,
                        Emin_eV=Emin, Emax_eV=Emax, inj_index=-1, N=a.n, seed=1, tag="c000", mock=True, wall_s=0.0)
            json.dump(meta, open(pre + "_meta.json", "w"), indent=1)
            print(sp, r, int(ok.sum()), int((phE > 1e18).sum()))


if __name__ == "__main__":
    main()
