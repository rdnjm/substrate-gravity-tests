"""Step 2b (WSL, env crp): check the kit's Lorentz-invariant photon attenuation against CRPropa.

Photons of fixed energy are injected at fixed comoving distance and propagated by CRPropa with
EMPairProduction on CMB, the URB and the EBL (no secondaries). The surviving fraction is compared with
exp(-tau) from the LI row of em_tables.npz. Pass criterion: |ratio - 1| < 0.05 + 3 sigma (binomial) for
every point with an expected survival above 1e-3. Writes logs/03_em_validate.json.
"""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import crpropa as crp
import kit_config as C
import cosmo

d = np.load("em_tables.npz")
tau_li, le_o, zo = d["tau"][0], d["logE_obs"], d["z"]
urb = os.environ.get("URB", C.URB_FIELD)
N = int(os.environ.get("NVAL", "20000"))
rows, ok_all = [], True
for E0 in (1e19, 1e20, 1e21):
    for D in (3.0, 10.0, 30.0, 100.0):
        sim = crp.ModuleList()
        sim.add(crp.SimplePropagation(0.1 * crp.kpc, 0.1 * crp.Mpc))
        sim.add(crp.Redshift())
        for name in ("CMB", urb, "IRB_Gilmore12"):
            sim.add(crp.EMPairProduction(getattr(crp, name)(), False))
        cnt = crp.ParticleCollector()
        obs = crp.Observer()
        obs.add(crp.Observer1D())
        obs.onDetection(cnt)
        sim.add(obs)
        src = crp.Source()
        src.add(crp.SourcePosition(crp.Vector3d(D * crp.Mpc, 0, 0)))
        src.add(crp.SourceRedshift1D())
        src.add(crp.SourceParticleType(22))
        src.add(crp.SourceEnergy(E0 * crp.eV))
        src.add(crp.SourceDirection(crp.Vector3d(-1, 0, 0)))
        sim.run(src, N, True)
        n_det = cnt.size() if hasattr(cnt, "size") else len(cnt)
        f_sim = n_det / N
        z = float(cosmo.z_of_dc(D))
        Eo = E0 / (1 + z)
        t = np.interp(z, zo, [np.interp(np.log10(Eo), le_o, tau_li[:, j]) for j in range(len(zo))])
        p_kit = float(np.exp(-t))
        sig = np.sqrt(max(p_kit * (1 - p_kit), 1e-12) / N)
        ok = (p_kit < 1e-3) or abs(f_sim - p_kit) < 0.05 * p_kit + 3 * sig
        ok_all &= ok
        rows.append(dict(E0_eV=E0, D_Mpc=D, z=z, crpropa=f_sim, kit=p_kit, sigma=sig, ok=bool(ok)))
        print(f"E0={E0:.0e} D={D:5.1f} Mpc  CRPropa {f_sim:.4f}  kit {p_kit:.4f}  {'ok' if ok else 'MISMATCH'}", flush=True)
json.dump(dict(urb=urb, N=N, rows=rows, all_ok=bool(ok_all)), open("logs/03_em_validate.json", "w"), indent=1)
print("EM validation", "PASSED" if ok_all else "FAILED - do not use the photon results until resolved")
