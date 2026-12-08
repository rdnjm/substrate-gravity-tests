"""Photon optical-depth tables with the LIV-shifted Breit-Wheeler threshold.

tau[ia, iE, iz] = int_0^{z} Gamma(E_obs (1+z'), z') c dt/dz' dz'   (attenuation only)
tau_regen       : same with Gamma set to 0 where E/2 > E_th(e -> e gamma). This is an upper bracket
                  on photon survival: a pair-produced leading electron above the e -> e gamma threshold
                  re-emits a photon carrying >= 0.494 E, and that photon is counted with its full energy.
Backgrounds: CMB (analytic, T0 = 2.73 K) plus tabulated fields exported from CRPropa
(01_export_fields.py -> fields.npz), with comoving density held at its z = 0 value.

Usage:  python em_tables.py --fields fields.npz --out em_tables.npz [--urb URB_Protheroe96]
"""
import argparse, json, os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import liv_physics as L
import cosmo
import kit_config as C


def build_field_fn(fields_npz=None, names=None):
    tabs = []
    if fields_npz is not None:
        d = np.load(fields_npz)
        for n in names:
            zg = d[n + "_z"] if (n + "_z") in d.files else None
            tabs.append(L.TabField(d["eps_eV"], d[n], zg))

    def fn(eps, z):
        out = L.cmb_dn_deps(eps, z)
        for t in tabs:
            out = out + t.dn_deps(eps, z)
        return out
    return fn


def gamma_table(field_fn, log_a, logE, zn, bw):
    """Gamma [1/m] on (zn, logE)."""
    E = 10.0 ** logE
    return np.array([L.pair_rate(E, field_fn, z, log_a, bw) for z in zn])


def tau_from_gamma(G, logE, zn, logEo, zo, mask=None):
    """Cumulative optical depth on the output grid (logEo, zo), integrating along each photon path:
    Gamma(E_obs (1+z), z) bilinear in (z, log E) of log Gamma."""
    from scipy.interpolate import RegularGridInterpolator
    zf = np.unique(np.concatenate([zo, np.linspace(0, zo[-1], 3001)]))
    lG = np.log(np.maximum(G, 1e-300))
    rgi = RegularGridInterpolator((zn, logE), lG, bounds_error=False, fill_value=None)
    lEz = logEo[:, None] + np.log10(1 + zf)[None, :]
    pts = np.stack([np.broadcast_to(zf, lEz.shape).ravel(), lEz.ravel()], axis=1)
    g = np.exp(rgi(pts)).reshape(lEz.shape)
    if mask is not None:
        g = g * mask(10 ** lEz)
    f = g * cosmo.dl_dz_m(zf)[None, :]
    cum = np.concatenate([np.zeros((len(logEo), 1)),
                          np.cumsum(0.5 * (f[:, 1:] + f[:, :-1]) * np.diff(zf)[None, :], axis=1)], axis=1)
    return np.array([np.interp(zo, zf, c) for c in cum])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fields", default=None, help="fields.npz from 01_export_fields.py (CMB-only if omitted)")
    ap.add_argument("--names", default="URB_Protheroe96,IRB_Gilmore12")
    ap.add_argument("--out", default="em_tables.npz")
    ap.add_argument("--log-a", default=None, help="comma list; default kit_config.LOG_A_GRID")
    ap.add_argument("--pair", default="sym", choices=["sym", "asym", "li"], help="pair-production threshold shift")
    args = ap.parse_args()
    L.PAIR_MODE = args.pair
    names = [n for n in args.names.split(",") if n] if args.fields else []
    fn = build_field_fn(args.fields, names)
    bw = L.BWIntegrals()
    logE = np.arange(17.5, 23.9001, 0.01)
    zn = np.arange(0.0, 3.0001, 0.1)
    logEo, zo = C.EM_LOGE_OBS, C.EM_Z
    grid = C.LOG_A_GRID if args.log_a is None else np.array([float(x) for x in args.log_a.split(",")])
    tau = np.zeros((len(grid) + 1, len(logEo), len(zo)), np.float32)
    tau_r = np.zeros_like(tau)
    t0 = time.time()
    for ia, la in enumerate([None] + list(grid)):
        G = gamma_table(fn, la, logE, zn, bw)
        tau[ia] = tau_from_gamma(G, logE, zn, logEo, zo)
        if la is None:
            tau_r[ia] = tau[ia]
        else:
            th_e = L.eth("egamma", la)
            tau_r[ia] = tau_from_gamma(G, logE, zn, logEo, zo, mask=lambda E: (E / 2 <= th_e).astype(float))
        print(f"[em_tables] log_a={la}  {time.time() - t0:.0f} s", flush=True)
    np.savez_compressed(args.out, log_a=np.asarray(grid), logE_obs=logEo, z=zo, tau=tau, tau_regen=tau_r,
                        fields=json.dumps(["CMB_analytic_T2.73"] + names), first_row_is_LI=True,
                        pair_mode=args.pair)
    print("wrote", args.out)


if __name__ == "__main__":
    main()
