"""End-to-end check of 05_analyse.py's LIV reweighting against brute-force Monte Carlo (no CRPropa).

Lossless mock propagation (E_obs = (E0/A)/(1+z)) and zero optical depth, so that the arrival spectrum
is known exactly. The brute-force path samples primaries and cools every nucleon with
liv_physics.cool_nucleon directly. The analysis path uses flat-injection runs, the nucleon-injection
density q_N, proton-run reweighting and the source-photon kernel. Pass: the median hadron and photon
ratios are within 4 % of 1 and the total photon yield within 3 %.
    python tests/test_reweighting.py          (about 1-2 min)
"""
import os, subprocess, sys, tempfile
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, HERE)
import numpy as np
import kit_config as C
import liv_physics as L
import analysis as AN
import cosmo

tmp = tempfile.mkdtemp(prefix="kit_selftest_")
grid = (-2.0, 0.0)
# zero-tau EM table on the kit's grids
tau = np.zeros((len(grid) + 1, len(C.EM_LOGE_OBS), len(C.EM_Z)), np.float32)
np.savez(os.path.join(tmp, "em_zero.npz"), log_a=np.array(grid), logE_obs=C.EM_LOGE_OBS, z=C.EM_Z, tau=tau,
         tau_regen=tau, fields="[]", first_row_is_LI=True)
py = sys.executable
subprocess.run([py, os.path.join(HERE, "tests", "make_mock_runs.py"), "--outdir", os.path.join(tmp, "runs"), "--n", "40000",
                "--lossless", "--species", "p,Fe"], check=True, cwd=HERE, stdout=subprocess.DEVNULL)
subprocess.run([py, os.path.join(HERE, "05_analyse.py"), "--runs", os.path.join(tmp, "runs"), "--em", os.path.join(tmp, "em_zero.npz"),
                "--out", os.path.join(tmp, "res"), "--variants", "all,handoff", "--grid=" + ",".join(map(str, grid)),
                "--dump-hist", os.path.join(tmp, "dump.npz")], check=True, cwd=HERE, stdout=subprocess.DEVNULL)
D = np.load(os.path.join(tmp, "dump.npz"))
rng = np.random.default_rng(7)


def brute(sp, v, la, N=200000):
    A, Z = C.SPECIES[sp]
    Emin, Emax = C.E_MIN_EV, Z * 10 ** C.LOG_EMAX_PER_Z
    Lmin, Lmax = cosmo.lt_of_dc(C.RANGES["near"][0]), cosmo.lt_of_z(C.Z_MAX)
    E0 = np.exp(rng.uniform(np.log(Emin), np.log(Emax), N))
    zs = cosmo.z_of_lt(rng.uniform(Lmin, Lmax, N))
    w = AN.Q(E0, A, Z, "main") * E0 * np.log(Emax / Emin) * (Lmax - Lmin) / N
    fl = dict(L.DEFAULT_FLAGS, **C.CHANNEL_VARIANTS[v])
    thr = L.min_open_threshold(la, fl)
    hE, hW, gE, gW = [], [], [], []
    for e0, z, wi in zip(E0, zs, w):
        e = e0 / A
        if e <= thr:
            hE.append(e / (1 + z)); hW.append(wi * A)
        else:
            Ef, ph, _ = L.cool_nucleon(e, la, fl)
            hE.append(Ef / (1 + z)); hW.append(wi * A)
            for x, wp in ph:
                gE.append(x / (1 + z)); gW.append(wi * A * wp)
    hh = np.histogram(np.log10(hE), bins=AN.EDGES, weights=hW)[0]
    hg = np.histogram(np.log10(np.maximum(gE, 1)), bins=AN.EDGES, weights=gW)[0] if gE else np.zeros(AN.NB)
    return hh, hg


def coarse(h):
    return h.reshape(-1, 10).sum(1)


cb = AN.EDGES[:-1].reshape(-1, 10)[:, 0] + 0.05
ok_all = True
for sp in ("p", "Fe"):
    for v in ("handoff", "all"):
        for la in grid:
            hb, gb = brute(sp, v, la)
            ha, ga = D[f"{v}|{sp}|{la:+.1f}|h"], D[f"{v}|{sp}|{la:+.1f}|g"]
            s = (cb >= 18.5) & (cb <= 20.6) & (coarse(hb) > 0)
            rh = np.median(coarse(ha)[s] / coarse(hb)[s])
            sg = (cb >= 18.5) & (cb <= 20.6) & (coarse(gb) > 0)
            rg = np.median(coarse(ga)[sg] / coarse(gb)[sg]) if sg.any() else 1.0
            rt = ga.sum() / gb.sum() if gb.sum() > 0 else 1.0
            ok = abs(rh - 1) < 0.04 and abs(rg - 1) < 0.04 and abs(rt - 1) < 0.03
            ok_all &= ok
            print(f"[{'ok' if ok else 'FAIL'}] {sp} {v} log_a={la:+.0f}: hadrons {rh:.3f}, photons {rg:.3f}, photon total {rt:.3f}")
print("ALL OK" if ok_all else "FAILED")
sys.exit(0 if ok_all else 1)
