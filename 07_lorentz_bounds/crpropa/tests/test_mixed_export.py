"""09_mixed_export.py against independent paths, on mock runs (no CRPropa):
  LI spectra vs 06_li_spectra.py (exact per-event Q) < 0.5 %; with the lattice term vs 05_analyse.py --dump-hist in the
  0.1-dex Auger bins < 3 % (one injection bin of 0.002 dex at the threshold edge) and totals < 0.1 %; photon integrals
  vs 05_analyse.py < 0.1 %; <lnA>, Var(lnA) vs a direct per-event computation (random nuclear IDs) < 0.01.
    python tests/test_mixed_export.py     (about 1 min)
"""
import glob, json, os, shutil, subprocess, sys, tempfile
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, HERE)
import numpy as np
import kit_config as C
import analysis as AN

py, tmp = sys.executable, tempfile.mkdtemp(prefix="kit_mixed_")
run = lambda *a: subprocess.run([py, *a], check=True, cwd=HERE, stdout=subprocess.DEVNULL)
run(os.path.join(HERE, "tests", "make_mock_runs.py"), "--outdir", os.path.join(tmp, "r0"), "--n", "20000", "--species", "p,Fe")
grid = (-2.0, 0.0)
run(os.path.join(HERE, "em_tables.py"), "--out", os.path.join(tmp, "em.npz"), "--log-a=" + ",".join(map(str, grid)))
rid, rng = os.path.join(tmp, "runs"), np.random.default_rng(3)
os.makedirs(rid)
for f in glob.glob(os.path.join(tmp, "r0", "*")):
    dst = os.path.join(rid, os.path.basename(f))
    if not f.endswith("_hadrons.txt"):
        shutil.copy(f, dst); continue
    out = []
    for ln in open(f).read().splitlines():
        if ln.startswith("#") or not ln.strip():
            out.append(ln); continue
        p = ln.split(); A = int(rng.choice([1, 4, 14, 28, 56])); p[1] = str(1000000000 + max(1, A // 2) * 10000 + A * 10)
        out.append("\t".join(p))
    open(dst, "w").write("\n".join(out) + "\n")
json.dump({"tmain": dict(C.SOURCES["main"])}, open(os.path.join(tmp, "x.json"), "w"))
run(os.path.join(HERE, "09_mixed_export.py"), "--runs", rid, "--em", os.path.join(tmp, "em.npz"), "--out", os.path.join(tmp, "mx.npz"),
    "--grid=" + ",".join(map(str, grid)), "--quick", "--extra-models", os.path.join(tmp, "x.json"))
run(os.path.join(HERE, "06_li_spectra.py"), "--runs", rid, "--out", os.path.join(tmp, "li.npz"))
run(os.path.join(HERE, "05_analyse.py"), "--runs", rid, "--em", os.path.join(tmp, "em.npz"), "--out", os.path.join(tmp, "res"),
    "--variants", "all", "--models", "main", "--escale", "1.0", "--no-report", "--grid=" + ",".join(map(str, grid)),
    "--dump-hist", os.path.join(tmp, "d.npz"))
X, L, D = np.load(os.path.join(tmp, "mx.npz")), np.load(os.path.join(tmp, "li.npz")), np.load(os.path.join(tmp, "d.npz"))
im, sps = list(X["models"]).index("tmain"), list(X["species"])
i0 = int(round((X["edges"][0] - AN.LE_LO) / AN.DLE)); i1 = i0 + X["H"].shape[-1]
cen = np.round(np.arange(18.45, 20.36, 0.1), 2)
fails = []


def pad(h):
    f = np.zeros(AN.NB); f[i0:i1] = h; return f


def check(name, ok, info=""):
    print(("[ok] " if ok else "[FAIL] ") + name, info)
    if not ok:
        fails.append(name)


for js, sp in enumerate(sps):
    a, b = X["H"][0, im, js].astype(float), L[f"{sp}|main"][i0:i1]; m = b > b.max() * 1e-3
    check(f"LI {sp} vs 06", np.max(np.abs(a[m] / b[m] - 1)) < 5e-3)
    for ia, la in enumerate(grid, start=1):
        a = AN.bin_counts(pad(X["H"][ia, im, js].astype(float)), cen); b = AN.bin_counts(D[f"all|{sp}|{la:+.1f}|h"], cen)
        m = b > b.max() * 1e-3
        check(f"LIV {sp} log_a={la} Auger bins", np.max(np.abs(a[m] / b[m] - 1)) < 0.03)
        check(f"LIV {sp} log_a={la} total", abs(X["H"][ia, im, js].sum() / D[f"all|{sp}|{la:+.1f}|h"][i0:i1].sum() - 1) < 1e-3)
        cols = [j for j, s in enumerate(X["ph_escale"]) if np.isclose(s, 1.0)]
        ref = np.array([AN.integral_above(D[f"all|{sp}|{la:+.1f}|g"], e * 1e18, 1.0) for e in (10, 20, 40)])
        g = X["G"][ia, im, js, cols]
        check(f"photons {sp} log_a={la}", np.allclose(g, ref, rtol=1e-3, atol=1e-300))
runs = AN.load_runs(rid)
for js, sp in enumerate(sps):
    A, Z = C.SPECIES[sp]; n0, n1, n2 = (np.zeros(AN.NB) for _ in range(3))
    for key, r in runs.items():
        if key[0] != sp:
            continue
        h = r["h"]; w = AN.Q(h["E0"], A, Z, "main") * AN.run_factor(h["E0"], h["X0"], r["meta"], "main")
        l = np.log(AN.mass_number(h["ID"]).astype(float)); x = np.log10(h["E"])
        n0 += AN.fine_hist(x, w); n1 += AN.fine_hist(x, w * l); n2 += AN.fine_hist(x, w * l * l)
    c0 = AN.bin_counts(n0, cen); ok = c0 > c0.max() * 1e-3
    m1 = AN.bin_counts(n1, cen)[ok] / c0[ok]; v = AN.bin_counts(n2, cen)[ok] / c0[ok] - m1 ** 2
    x0 = AN.bin_counts(pad(X["H"][0, im, js].astype(float)), cen)[ok]
    mx = AN.bin_counts(pad(X["H1"][0, im, js].astype(float)), cen)[ok] / x0
    vx = AN.bin_counts(pad(X["H2"][0, im, js].astype(float)), cen)[ok] / x0 - mx ** 2
    check(f"lnA moments {sp}", np.max(np.abs(m1 - mx)) < 0.01 and np.max(np.abs(v - vx)) < 0.01)
check("mass_number decoding", list(AN.mass_number([1000010010, 1000260560, 1000000010, 2212])) == [1, 56, 1, 1])
print("ALL OK" if not fails else f"FAILED: {fails}")
sys.exit(1 if fails else 0)
