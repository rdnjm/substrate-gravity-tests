"""Step 1 (WSL, env crp): export CRPropa photon fields to fields.npz and check unit conventions.

CRPropa's PhotonField.getPhotonDensity(eps [J], z) returns eps dn/deps, comoving, in 1/m^3
(include/crpropa/PhotonBackground.h). The CMB export is compared with the analytic blackbody of
liv_physics.cmb_dn_deps (same T0 = 2.73 K); the script stops if they differ by more than 1 %.
"""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import crpropa as crp
import liv_physics as L

eps = np.logspace(-12, 2, 1401)                 # eV
zg = np.array([0.0, 0.25, 0.5, 1.0, 1.5, 2.0, 3.0])
out, meta = {"eps_eV": eps}, {}
for name in ["CMB", "URB_Protheroe96", "URB_Nitu21", "URB_Fixsen11", "IRB_Gilmore12"]:
    try:
        f = getattr(crp, name)()
    except Exception as e:                       # field not available in this CRPropa version
        meta[name] = f"unavailable: {e!r}"
        continue
    zdep = bool(f.hasRedshiftDependence()) if hasattr(f, "hasRedshiftDependence") else False
    if zdep:
        G = np.array([[f.getPhotonDensity(e * crp.eV, z) for e in eps] for z in zg])
        out[name] = G
        out[name + "_z"] = zg
    else:
        out[name] = np.array([f.getPhotonDensity(e * crp.eV, 0.0) for e in eps])
    meta[name] = dict(redshift_dependent=zdep)

G_an = L.cmb_dn_deps(eps) * eps
m = G_an > 1e-12 * G_an.max()
ratio = out["CMB"][m] / G_an[m]
meta["CMB_check"] = dict(median=float(np.median(ratio)), min=float(ratio.min()), max=float(ratio.max()))
print(json.dumps(meta, indent=1))
np.savez_compressed("fields.npz", **out)
with open("logs/01_fields_meta.json", "w") as fh:
    json.dump(meta, fh, indent=1)
if abs(np.median(ratio) - 1) > 0.01:
    sys.exit("CMB from CRPropa does not match the analytic blackbody: unit convention differs; stop and report.")
print("fields.npz written; CMB convention check passed")
