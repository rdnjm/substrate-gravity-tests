"""Kernel-level locality test of the long-range first-law excess (prereg_modular_locality.md).

Helpers: mlt_hp.py (high-precision Gamma and exact modular kernel, python-flint), mlt_core.py (BKM metric, local
subspace, projections, nested range projections), mlt_probes.py (Daleckii-Krein responses). Repo code:
02_entanglement_equilibrium/long_range/src (free_fermion_first_law.py, first_law_response.py).

Usage (from the workspace):  python modular_locality_test.py validate   -> planted_signal_validation.csv
                             python modular_locality_test.py real       -> modular_locality_results.csv (+ gates, ranges)
Environment notes: no multiprocessing (sandbox); BLAS threads do the parallel work.
"""
import os, sys, time, json
HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.environ.get("LR_SRC", os.path.normpath(os.path.join(HERE, "..", "..", "src")))  # repo: long_range/src
RES = os.environ.get("RESULTS_DIR", os.path.join(HERE, "mlt_results")); os.makedirs(RES, exist_ok=True)
sys.path.insert(0, SRC); sys.path.insert(0, HERE)
import numpy as np, pandas as pd
import free_fermion_first_law as ffl
import first_law_response as flr
import mlt_hp as hp
import mlt_core as mc
import mlt_probes as mpb

ALPHAS = (3.25, 3.5, 3.75)
LAM = 0.5
LS = (16, 32, 64)
DGRID = (0, 1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48)
PREC = {16: 1200, 32: 1200, 64: 1200, 128: 2400}
CACHE = os.path.join(RES, "cache"); os.makedirs(CACHE, exist_ok=True)
PLANT_BASE = os.environ.get("PLANT_BASE", "v2")


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def tag(N, lam, al):
    return f"N{N}_lam{lam:g}_a{'inf' if not np.isfinite(al) else f'{al:g}'}"


# --------------------------------------------------------------------------------------------- exact kernels
def exact_kernel(N, lam, al, l, prec=None, check_prec=False):
    """W_exact at high precision + gates G1/G2 inputs. Cached on disk."""
    prec = prec or PREC[l]
    fn = os.path.join(CACHE, f"W_{tag(N, lam, al)}_l{l}_p{prec}.npz")
    if os.path.exists(fn):
        Z = dict(np.load(fn)); Z["gates"] = json.loads(str(Z["gates"])); return Z
    t = time.time()
    while True:
        try:
            G, v = hp.gamma_profile_hp(N, lam, al, l, prec)
            GA = hp.gamma_A_hp(G, l, l)
            r = hp.exact_kernel_hp(GA, prec)
            break
        except ValueError:
            if prec >= 3600: raise
            prec = int(prec * 1.5); log("  raising precision to", prec)
    GAd = np.array([[float(x.mid()) for x in row] for row in GA.tolist()])
    U, om = r["U"], r["om"]
    gates = dict(prec=prec, rad=r["rad"], imax=r["imax"], eps_max=float(np.abs(om).max()),
                 recon=float(np.abs(U @ np.diag(np.tanh(om / 2)) @ U.conj().T - 1j * GAd).max()),
                 unitarity=float(np.abs(U.conj().T @ U - np.eye(2 * l)).max()), t=time.time() - t)
    if check_prec:
        p2 = int(prec * 1.5)
        G2_, _ = hp.gamma_profile_hp(N, lam, al, l, p2)
        r2 = hp.exact_kernel_hp(hp.gamma_A_hp(G2_, l, l), p2)
        import flint
        flint.ctx.prec = p2
        n = 2 * l; mx = 0.0
        for i in range(n):
            for j in range(n):
                mx = max(mx, float((r2["Wc"][i, j] - r["Wc"][i, j]).abs_upper()))
        gates["prec_check_bits"] = p2; gates["prec_check_maxdiff"] = mx
    np.savez(fn, W=r["W"], U=U, om=om, GAd=GAd, v=float(v.mid()), gates=json.dumps(gates))
    Z = dict(np.load(fn)); Z["gates"] = gates
    return Z


# --------------------------------------------------------------------------------------------- probes
def probe_meta(ring, l):
    a, sites, rows, A_, B_ = ring.interval(l)
    meta = []
    for w in (1.0, 1.5, 2.5):
        for c in np.arange(A_ - l / 4, B_ + l / 4 + 1e-9, 0.5):
            meta.append(("bump", w, float(c)))
    meta.append(("centred", 2.0, float((A_ + B_) / 2)))
    for s in range(int(np.ceil(A_ - l / 4)), int(np.floor(B_ + l / 4)) + 1):
        meta.append(("site", 0.0, float(s)))
        meta.append(("nnbond", 0.0, float(s)))
    return meta


def term_index(ring, kind, s):
    s = int(s) % ring.N
    if kind == "site":
        return np.where((ring.r == 0) & (ring.si == s))[0][0]
    return np.where((ring.r == 1) & (ring.si == s))[0][0]


def probes(N, lam, al, lmax, ring=None, centred_only=False):
    """dGamma restricted to the l = lmax interval for every probe of the lmax window (cached)."""
    fn = os.path.join(CACHE, f"probes_{tag(N, lam, al)}_l{lmax}{'_c' if centred_only else ''}.npz")
    if os.path.exists(fn):
        Z = np.load(fn, allow_pickle=True); return Z["dG"], list(map(tuple, Z["meta"]))
    ring = ring or flr.Ring(N, lam, al)
    a, sites, rows, A_, B_ = ring.interval(lmax)
    R = mpb.Responder(ring, rows)
    meta = probe_meta(ring, lmax)
    if centred_only:
        meta = [m for m in meta if m[0] == "centred"]
    dG = np.zeros((len(meta), 2 * lmax, 2 * lmax))
    for i, (kind, w, c) in enumerate(meta):
        dG[i] = R.bump(c, w) if kind in ("bump", "centred") else R.term(term_index(ring, kind, c))
    np.savez(fn, dG=dG, meta=np.array(meta, dtype=object))
    return dG, meta


def sub_block(ring, lmax, l, dG, meta):
    """Restrict probes of the lmax window to the l interval and to the l window."""
    a, sites, rows, A_, B_ = ring.interval(l)
    _, _, rows_m, _, _ = ring.interval(lmax)
    idx = np.searchsorted(rows_m, rows)
    keep = [i for i, (k, w, c) in enumerate(meta)
            if (k == "centred") or (A_ - l / 4 - 1e-9 <= c <= B_ + l / 4 + 1e-9)]
    return dG[keep][:, idx][:, :, idx], [meta[i] for i in keep]


# --------------------------------------------------------------------------------------------- analysis
def metric_from_kernel(W):
    """U, om from the double-precision eigendecomposition of i W (well conditioned in om)."""
    w, U = np.linalg.eigh(1j * W)
    return U, -w


def analyse(ring, l, W, U, om, dG=None, ranges=False, Ds=DGRID):
    """Kernel-level and probe-level decomposition for one state."""
    Wbw, X, beta, E, T = mc.bw_kernel(ring, l)
    met = mc.Metric("bkm", U, om)
    dW = W - Wbw
    Gm = met.gram(E)
    coef, loc, perp, rel_solve, cond = mc.project(met, E, dW, gram=Gm)
    nW = met.norm(W); n_all = met.norm(dW); n_loc = met.norm(loc); n_perp = met.norm(perp)
    out = dict(normW=nW, mu=n_all / nW, mu_loc=n_loc / nW, mu_perp=n_perp / nW, cond_L=cond, rel_solve=rel_solve,
               pyth=abs(n_all ** 2 - n_loc ** 2 - n_perp ** 2) / n_all ** 2,
               X=X, beta=beta, coef=coef, beff_ratio=1 + (ring.v / (2 * np.pi)) * coef / beta,
               A=T["A"], B=T["B"], dW=dW, loc=loc, perp=perp, Wbw=Wbw, E=E)
    if dG is not None:
        out["S"] = mc.pairing(W, dG); out["Kbw"] = mc.pairing(Wbw, dG)
        out["Eloc"] = mc.pairing(loc, dG); out["Eperp"] = mc.pairing(perp, dG)
        edge = ((X - T["A"]) < 3) | ((T["B"] - X) < 3)
        out["Eedge"] = mc.pairing(np.tensordot(coef * edge, E, axes=1), dG)
        out["Eint"] = mc.pairing(np.tensordot(coef * ~edge, E, axes=1), dG)
    if ranges:
        Gf, p, q, d = mc.bkm_full_gram(U, met.F, l)
        Ev = np.array([mc.vec(Ex, p, q) for Ex in E])
        DD = [D for D in Ds if D <= l - 2]
        rem = mc.nested_range_projection(Gf, p, q, d, Ev, mc.vec(dW, p, q), DD)
        rn = {-1: n_perp}
        for D in DD:
            rn[D] = float(np.sqrt(max(rem[D] @ Gf @ rem[D], 0.0)))
        out["range_norms"] = rn
        if dG is not None:
            out["range_probe"] = {D: mc.pairing(mc.unvec(rem[D], p, q, 2 * l), dG) for D in DD}
    return out


def kernel_excess(A, B0):
    """lambda-induced kernel-level quantities: A = analysis of the lambda (or planted) state, B0 = lambda = 0 baseline."""
    D_all = A["mu"] ** 2 - B0["mu"] ** 2
    D_loc = A["mu_loc"] ** 2 - B0["mu_loc"] ** 2
    D_perp = A["mu_perp"] ** 2 - B0["mu_perp"] ** 2
    phi = np.sqrt(max(D_perp, 0.0) / D_all) if D_all > 0 else np.nan
    return dict(D_all=D_all, D_loc=D_loc, D_perp=D_perp, phi=phi)


def verdict(phi):
    if not np.isfinite(phi): return "no lambda-induced discrepancy"
    return "local reweighting" if phi <= 0.2 else ("non-local" if phi >= 0.5 else "mixed")


def range_D90(A, B0, floor_rel=1e-6):
    """s(D) and D90 for the lambda-induced non-local part (G7 floor)."""
    nA, nB = A["normW"], B0["normW"]
    Ds = sorted(k for k in A["range_norms"] if k >= 0)
    D_perp = (A["range_norms"][-1] / nA) ** 2 - (B0["range_norms"][-1] / nB) ** 2
    seq = [A["range_norms"][-1]] + [A["range_norms"][D] for D in Ds]
    nonmono = max([0.0] + [seq[i + 1] - seq[i] for i in range(len(seq) - 1)]) / nA
    floor = max(floor_rel, nonmono)
    s = {}
    for D in Ds:
        x = (A["range_norms"][D] / nA) ** 2 - (B0["range_norms"].get(D, 0.0) / nB) ** 2
        s[D] = x / D_perp if D_perp > 0 else np.nan
        if A["range_norms"][D] / nA <= floor: s[D] = 0.0
    resolved = D_perp > 100 * floor ** 2
    D90 = next((D for D in Ds if s[D] <= 0.1), Ds[-1] + 1)
    return dict(s=s, D90=D90 if resolved else np.nan, resolved=resolved, nonmono_rel=nonmono, D_perp=D_perp)


def range_class(D90s):
    d16, d32, d64 = (D90s.get(16, np.nan), D90s.get(32, np.nan), D90s.get(64, np.nan))
    if not np.all(np.isfinite([d16, d32, d64])): return "unresolved"
    if d64 <= 8 and d64 <= d16 + 2: return "fixed lattice range"
    if d32 >= 8 and d64 >= 16: return "growing with l"
    return "intermediate"


def probe_excess(A, B0, meta_mask=None):
    """Normalised probe-level excess vectors e, e_loc, e_perp (lambda minus baseline), see prereg."""
    sA = np.linalg.norm(A["S"]); sB = np.linalg.norm(B0["S"])
    E = (A["S"] - A["Kbw"]) / sA - (B0["S"] - B0["Kbw"]) / sB
    El = A["Eloc"] / sA - B0["Eloc"] / sB
    Ep = A["Eperp"] / sA - B0["Eperp"] / sB
    return E, El, Ep


def slope(ls, y):
    y = np.abs(np.asarray(y, float))
    if np.any(~np.isfinite(y)) or np.any(y <= 0): return np.nan
    return -np.polyfit(np.log(ls), np.log(y), 1)[0]


# --------------------------------------------------------------------------------------------- gates
def entropy_rows(G, rows):
    nu = np.linalg.eigvalsh(1j * G[np.ix_(rows, rows)]); nu = nu[nu > 0]
    p = np.clip((1 + nu) / 2, 1e-300, 1); q = np.clip((1 - nu) / 2, 1e-300, 1)
    return float(-np.sum(p * np.log(p) + q * np.log(q)))


def fd_dS(ring, rows, dc, e=2e-3):
    """Richardson finite difference of S_A along c -> c + eps dc (double precision)."""
    val = {}
    for s in (e, -e, 2 * e, -2 * e):
        A = ring._assemble(ring.c + s * dc)
        w, V = np.linalg.eigh(1j * A)
        G = np.real(1j * (V * np.sign(w)) @ V.conj().T)
        G = G if 0.25 * np.sum(A * G) <= -0.25 * np.sum(A * G) else -G
        val[s] = entropy_rows(G, rows)
    d1 = (val[e] - val[-e]) / (2 * e); d2 = (val[2 * e] - val[-2 * e]) / (4 * e)
    return (4 * d1 - d2) / 3


def fd_probes(ring, l):
    a, sites, rows, A_, B_ = ring.interval(l)
    c0 = a + l // 2
    return [("centred", ring.bump_scale((A_ + B_) / 2, 2.0, "mid")),
            ("edge_w1", ring.bump_scale(A_ + 0.5, 1.0, "mid")),
            ("outside_w1", ring.bump_scale(B_ + 2, 1.0, "mid")),
            ("site_centre", (lambda dc: (dc.__setitem__(term_index(ring, 'site', c0), ring.c[term_index(ring, 'site', c0)]), dc)[1])(np.zeros(len(ring.c))))]


# --------------------------------------------------------------------------------------------- planted signals
def planted_nonlocal(ring, l, kind, seed):
    """Unit-scale random non-local kernel of a given class (prereg N1-N5)."""
    rng = np.random.default_rng(1000 * seed + {"N1": 1, "N2": 2, "N3": 3, "N4": 4, "N5": 5}[kind] + 17 * l)
    n = 2 * l
    p, q, d = mc.pair_list(l)
    _, sup = mc.separation_labels(ring, l)
    off = ~sup[p, q]
    v = np.zeros(len(p))
    if kind == "N1": m = off & (d >= 2) & (d <= 4)
    elif kind == "N2": m = off & (d >= 4) & (d <= 8)
    elif kind == "N3": m = off & (d >= max(1, l // 4))
    elif kind == "N4":
        sp, sq = p // 2, q // 2
        m = off & (sp + sq == l - 1) & (sp != sq)
    if kind in ("N1", "N2", "N3", "N4"):
        v[m] = rng.standard_normal(m.sum())
        return mc.unvec(v, p, q, n)
    # N5: term-by-term reweighting of H bonds with r >= 4 inside A
    T = mc.terms_in_A(ring, l)
    s = T["r"] >= 4
    beta = ring.beta(T["x"], T["A"], T["B"])
    vals = 0.1 * (2 * np.pi / ring.v) * beta[s] * 2 * T["c"][s] * rng.standard_normal(s.sum())
    return mc.antisym(n, T["p"][s], T["q"][s], vals)


def local_profile(X, A_, B_, l, kind, seed=0):
    u = np.minimum(X - A_, B_ - X) - 0.5
    if kind == "edge": return 0.10 * np.exp(-u / 1.5) + 0.01
    if kind == "interior": return 0.01 * np.cos(np.pi * (X - (A_ + B_) / 2) / l)
    rng = np.random.default_rng(99 + l + seed)
    return 0.01 * rng.standard_normal(len(X))


def validate():
    N = 1024
    rows_out = []
    ring0 = flr.Ring(N, 0.0, np.inf)
    dG0m, meta0m = probes(N, 0.0, np.inf, 64, ring0)
    B0 = {}
    for l in LS:
        K = exact_kernel(N, 0.0, np.inf, l, check_prec=(l == 64))
        dG, meta = sub_block(ring0, 64, l, dG0m, meta0m)
        B0[l] = analyse(ring0, l, K["W"], K["U"], K["om"], dG, ranges=True)
        B0[l]["meta"] = meta; B0[l]["Wbw0"] = mc.bw_kernel(ring0, l)[0]; B0[l]["W"] = K["W"]
        B0[l]["met"] = mc.Metric("bkm", K["U"], K["om"])
        log("baseline l", l, "mu", B0[l]["mu"], "mu_perp", B0[l]["mu_perp"])
    rt_rows, rng_rows = [], []
    for al in ALPHAS:
        ringA = flr.Ring(N, LAM, al)
        dGAm, metaAm = probes(N, LAM, al, 64, ringA)
        for l in LS:
            dG, meta = sub_block(ringA, 64, l, dGAm, metaAm)
            assert [m[:2] for m in meta] == [m[:2] for m in B0[l]["meta"]]
            isb = np.array([m[0] == "bump" for m in meta]); ic = [i for i, m in enumerate(meta) if m[0] == "centred"][0]
            WbwA, X, beta, E, T = mc.bw_kernel(ringA, l)
            # v1 (failed, see prereg v2): base = W_exact(0) + [W_BW(0.5, alpha) - W_BW(0)]
            # v2: planted states are the BW state of the long-range chain plus the plant
            base = (B0[l]["W"] + (WbwA - B0[l]["Wbw0"])) if PLANT_BASE == "v1" else WbwA.copy()
            met0 = B0[l]["met"]
            Kbw_b = mc.pairing(WbwA, dG[isb])
            cases = []
            for prof in ("edge", "interior", "random"):
                cases.append(dict(profile=prof, cls="none", rho=0.0, seed=0))
            for cls in ("N1", "N2", "N3", "N4", "N5"):
                for rho in (0.01, 0.03, 0.1, 0.3, 1.0, 3.0):
                    for seed in (0, 1):
                        cases.append(dict(profile="edge", cls=cls, rho=rho, seed=seed))
            for cls in ("N3", "N4"):
                for seed in (0, 1):
                    cases.append(dict(profile="edge", cls=cls, rho="reviewer", seed=seed))
            Dl_cache = {}
            for cs in cases:
                prof = cs["profile"]
                if prof not in Dl_cache:
                    g = local_profile(X, T["A"], T["B"], l, prof)
                    Dl_cache[prof] = (2 * np.pi / ringA.v) * np.tensordot(beta * g, E, axes=1)
                Dl = Dl_cache[prof]
                if cs["cls"] == "none":
                    Nk = np.zeros_like(Dl); eta = 0.0
                else:
                    Nk = planted_nonlocal(ringA, l, cs["cls"], cs["seed"]); Nk = Nk / met0.norm(Nk)
                    if cs["rho"] == "reviewer":
                        eta = 0.03 * np.linalg.norm(Kbw_b) / np.linalg.norm(mc.pairing(Nk, dG[isb]))
                    else:
                        eta = cs["rho"] * met0.norm(Dl)
                plant = Dl + eta * Nk
                Wt = base + plant
                U, om = metric_from_kernel(Wt)
                A = analyse(ringA, l, Wt, U, om, dG)
                kx = kernel_excess(A, B0[l])
                metT = mc.Metric("bkm", U, om)
                _, ploc, pperp, _, _ = mc.project(metT, E, plant)
                phi_true = metT.norm(pperp) / metT.norm(plant)
                e, el, ep = probe_excess(A, B0[l])
                a = mc.pairing(eta * Nk, dG) / np.linalg.norm(A["S"])
                kappa = float(ep @ a / (a @ a)) if eta > 0 else np.nan
                row = dict(alpha=al, l=l, profile=prof, cls=cs["cls"], rho=cs["rho"], seed=cs["seed"], eta=eta,
                           phi_true=phi_true, phi=kx["phi"], D_all=kx["D_all"], D_perp=kx["D_perp"],
                           verdict=verdict(kx["phi"]), verdict_true=verdict(phi_true),
                           mu=A["mu"], mu_loc=A["mu_loc"], mu_perp=A["mu_perp"],
                           probe_phi=np.linalg.norm(ep) / np.linalg.norm(e), probe_capture_kappa=kappa,
                           nonlocal_probe_share=np.linalg.norm(a) / np.linalg.norm(e) if eta > 0 else 0.0,
                           centred_e=e[ic], centred_eperp=ep[ic])
                # PV0 round trip
                if cs["seed"] == 0 and cs["cls"] in ("none", "N1", "N3") and cs["rho"] in (0.0, 0.03, 1.0) \
                        and (cs["cls"] != "none" or prof == "edge"):
                    t0 = time.time()
                    GAt, _ = hp.gamma_from_kernel_hp(Wt, PREC[l])
                    rr = hp.exact_kernel_hp(GAt, PREC[l])
                    werr = hp.wc_minus_double(rr["Wc"], Wt)
                    A2 = analyse(ringA, l, rr["W"], rr["U"], rr["om"], dG)
                    kx2 = kernel_excess(A2, B0[l])
                    row.update(rt_phi=kx2["phi"], rt_dphi=abs(kx2["phi"] - kx["phi"]), rt_Werr=werr,
                               rt_seconds=time.time() - t0)
                # PV4 range subset
                if al == 3.5 and cs["seed"] == 0 and cs["rho"] in (1.0, 3.0) and cs["cls"] in ("N1", "N2", "N3", "N4"):
                    Ar = analyse(ringA, l, Wt, U, om, None, ranges=True)
                    rd = range_D90(Ar, B0[l])
                    row.update(D90=rd["D90"], range_resolved=rd["resolved"], range_nonmono=rd["nonmono_rel"],
                               s_profile=json.dumps({int(k): float(v) for k, v in rd["s"].items()}))
                rows_out.append(row)
            log("alpha", al, "l", l, "cases", len(cases))
            pd.DataFrame(rows_out).to_csv(os.path.join(RES, "planted_signal_validation.csv"), index=False)
    df = pd.DataFrame(rows_out)
    df.to_csv(os.path.join(RES, "planted_signal_validation.csv"), index=False)
    # baseline record for the real run
    bl = [dict(l=l, mu=B0[l]["mu"], mu_loc=B0[l]["mu_loc"], mu_perp=B0[l]["mu_perp"],
               ranges=json.dumps({int(k): float(v) for k, v in B0[l]["range_norms"].items()})) for l in LS]
    pd.DataFrame(bl).to_csv(os.path.join(RES, "baseline_lambda0_N1024.csv"), index=False)
    return df


# --------------------------------------------------------------------------------------------- real run
def fd_multi(ring, dc, ls, e=2e-3):
    """Richardson FD of S_A for several centred intervals sharing the perturbed ground states."""
    val = {}
    rows = {l: ring.interval(l)[2] for l in ls}
    for s in (e, -e, 2 * e, -2 * e):
        A = ring._assemble(ring.c + s * dc)
        w, V = np.linalg.eigh(1j * A)
        G = np.real(1j * (V * np.sign(w)) @ V.conj().T)
        G = G if 0.25 * np.sum(A * G) <= -0.25 * np.sum(A * G) else -G
        val[s] = {l: entropy_rows(G, rows[l]) for l in ls}
    out = {}
    for l in ls:
        d1 = (val[e][l] - val[-e][l]) / (2 * e); d2 = (val[2 * e][l] - val[-2 * e][l]) / (4 * e)
        out[l] = (4 * d1 - d2) / 3
    return out


def repo_Kgeo(ring, l, dG_local):
    """K'_geo with the repo's own placement code (first_law_response.Ring.placement_weights, rule 'mid')."""
    a, sites, rows, A_, B_ = ring.interval(l)
    w = ring.placement_weights(l, "mid")
    nz = w != 0
    pos = {r_: n for n, r_ in enumerate(rows)}
    p = np.array([pos[x] for x in ring.j[nz]]); q = np.array([pos[x] for x in ring.k[nz]])
    return (2 * np.pi / ring.v) * np.sum(w[nz] * ring.c[nz] * dG_local[..., p, q], axis=-1)


def run_config(N, lam, al, ls, lmax, full_probes=True, ranges=True, fd_all=True, check_prec_l=None):
    """Analyse one (N, lambda, alpha) for intervals ls; returns dict l -> analysis (+ gate dict)."""
    ring = flr.Ring(N, lam, al)
    dGm, metam = probes(N, lam, al, lmax, ring, centred_only=not full_probes)
    res = {}
    for l in ls:
        K = exact_kernel(N, lam, al, l, check_prec=(check_prec_l == l))
        dG, meta = sub_block(ring, lmax, l, dGm, metam)
        A = analyse(ring, l, K["W"], K["U"], K["om"], dG, ranges=ranges)
        a, sites, rows, A_, B_ = ring.interval(l)
        GAd_ring = ring.G[np.ix_(rows, rows)]
        g = dict(K["gates"])
        g["G1_maxdiff"] = float(np.abs(K["GAd"] - GAd_ring).max())
        SDK = np.array([ring.dS(GAd_ring, d) for d in dG])
        g["G3a_maxrel"] = float(np.abs(A["S"] - SDK).max() / np.abs(SDK).max())
        g["G3a_failing_probes"] = int(np.sum(np.abs(A["S"] - SDK) > 1e-9 * np.abs(SDK).max()))
        Krepo = repo_Kgeo(ring, l, dG)
        g["G4_maxrel"] = float(np.abs(Krepo - A["Kbw"]).max() / np.abs(Krepo).max())
        g["G6_closure"] = float(np.abs(A["Eloc"] + A["Eperp"] - (A["S"] - A["Kbw"])).max() / np.abs(A["S"] - A["Kbw"]).max())
        g["G6_cond"] = float(A["cond_L"]); g["G6_pyth"] = float(A["pyth"])
        A["gates"] = g; A["meta"] = meta; A["v"] = ring.v; A["SDK"] = SDK
        res[l] = A
        log(tag(N, lam, al), "l", l, "mu", A["mu"], "mu_perp", A["mu_perp"], "G1", g["G1_maxdiff"], "G3a", g["G3a_maxrel"])
    # G3b finite differences (shared perturbed ground states)
    fdp = fd_probes(ring, max(ls)) if fd_all else fd_probes(ring, max(ls))[:1]
    for name, dc in fdp:
        if name != "centred" and len(ls) > 0:
            pass
        fd = fd_multi(ring, dc, ls)
        for l in ls:
            a, sites, rows, A_, B_ = ring.interval(l)
            R = mpb.Responder(ring, rows)
            K = exact_kernel(N, lam, al, l)
            Sx = float(mc.pairing(K["W"], R.dGA(dc)))
            res[l]["gates"][f"G3b_{name}_absdiff"] = abs(fd[l] - Sx)
            res[l]["gates"][f"G3b_{name}_tol"] = 2e-6 * abs(Sx) + 1e-12
            res[l]["gates"][f"G3b_{name}_pass"] = bool(abs(fd[l] - Sx) <= 2e-6 * abs(Sx) + 1e-12)
    return ring, res


def committed_centred(N, lam, al, l):
    for f in ("nonlocality_confirmation.csv", "nonlocality_scan.csv", "nonlocality_size_check.csv"):
        fn = os.path.join(SRC, "..", "results", f)
        if not os.path.exists(fn): continue
        d = pd.read_csv(fn)
        if "where" in d: d = d[d["where"] == "inside"]
        if "sig" in d: d = d[d["sig"] == 2.0]
        al_m = (d.alpha == al) if np.isfinite(al) else ~np.isfinite(d.alpha.astype(float))
        m = d[(d.N == N) & (d.lam == lam) & al_m & (d.l == l)]
        if len(m): return float(m.dS.iloc[0]), float(m.dK.iloc[0]), f
    return np.nan, np.nan, ""


def state_rows(N, lam, al, res, B0, part):
    rows = []
    for l, A in res.items():
        ic = [i for i, m in enumerate(A["meta"]) if m[0] == "centred"][0]
        row = dict(part=part, N=N, lam=lam, alpha=al, l=l, mu=A["mu"], mu_loc=A["mu_loc"], mu_perp=A["mu_perp"],
                   phi_state=A["mu_perp"] / A["mu"], normW=A["normW"])
        # centred bump (repo definition r = E/K'_BW)
        r_tot = (A["S"][ic] - A["Kbw"][ic]) / A["Kbw"][ic]
        row.update(r_centred=r_tot, rloc_centred=A["Eloc"][ic] / A["Kbw"][ic], rperp_centred=A["Eperp"][ic] / A["Kbw"][ic],
                   redge_centred=A["Eedge"][ic] / A["Kbw"][ic], rint_centred=A["Eint"][ic] / A["Kbw"][ic],
                   dS_centred=A["S"][ic], dK_centred=A["Kbw"][ic])
        dS_c, dK_c, src = committed_centred(N, lam, al, l)
        row.update(G5_src=src, G5_dS_rel=abs(A["S"][ic] - dS_c) / abs(dS_c) if src else np.nan,
                   G5_dK_rel=abs(A["Kbw"][ic] - dK_c) / abs(dK_c) if src else np.nan)
        X, br = A["X"], A["beff_ratio"]
        row.update(beff_edge=0.5 * (br[0] + br[-1]), beff_centre=br[len(br) // 2], beff_edge2=0.5 * (br[1] + br[-2]))
        if B0 is not None and l in B0:
            B = B0[l]
            kx = kernel_excess(A, B)
            row.update(D_all=kx["D_all"], D_loc=kx["D_loc"], D_perp=kx["D_perp"], phi=kx["phi"],
                       base_ratio=B["mu"] / A["mu"], G8_pass=bool(B["mu"] / A["mu"] <= 0.1))
            row["verdict"] = verdict(kx["phi"]) if row["G8_pass"] else "baseline-limited"
            icB = [i for i, m in enumerate(B["meta"]) if m[0] == "centred"][0]
            rB = (B["S"][icB] - B["Kbw"][icB]) / B["Kbw"][icB]
            row.update(e_centred=r_tot - rB, eloc_centred=row["rloc_centred"] - B["Eloc"][icB] / B["Kbw"][icB],
                       eperp_centred=row["rperp_centred"] - B["Eperp"][icB] / B["Kbw"][icB],
                       eedge_centred=row["redge_centred"] - B["Eedge"][icB] / B["Kbw"][icB],
                       eint_centred=row["rint_centred"] - B["Eint"][icB] / B["Kbw"][icB])
            if len(A["meta"]) > 1:
                e, el, ep = probe_excess(A, B)
                kinds = np.array([m[0] for m in A["meta"]])
                for nm, msk in (("bumps", kinds == "bump"), ("terms", np.isin(kinds, ["site", "nnbond"])),
                                ("all", np.ones(len(kinds), bool))):
                    row[f"probe_phi_{nm}"] = np.linalg.norm(ep[msk]) / np.linalg.norm(e[msk])
                    row[f"probe_loc_{nm}"] = np.linalg.norm(el[msk]) / np.linalg.norm(e[msk])
            if "range_norms" in A and "range_norms" in B:
                rd = range_D90(A, B)
                row.update(D90=rd["D90"], range_resolved=rd["resolved"], range_nonmono=rd["nonmono_rel"],
                           s_profile=json.dumps({int(k): float(v) for k, v in rd["s"].items()}))
        if "range_norms" in A:
            row["range_norms_state"] = json.dumps({int(k): float(v / A["normW"]) for k, v in A["range_norms"].items()})
        g = A["gates"]
        for k, v in g.items(): row[f"gate_{k}"] = v
        rows.append(row)
    return rows


def real(part="main"):
    rows = []
    if part in ("main", "n2048"):
        N = 1024 if part == "main" else 2048
        full = part == "main"
        _, B0 = run_config(N, 0.0, np.inf, LS, 64, full_probes=full, ranges=full, fd_all=full,
                           check_prec_l=64 if full else None)
        rows += state_rows(N, 0.0, np.inf, B0, None, part)
        for al in ALPHAS:
            _, R = run_config(N, LAM, al, LS, 64, full_probes=full, ranges=full, fd_all=full,
                              check_prec_l=64 if (full and al == 3.25) else None)
            rows += state_rows(N, LAM, al, R, B0, part)
            pd.DataFrame(rows).to_csv(os.path.join(RES, f"real_{part}.csv"), index=False)
    elif part == "l128":
        for N in (1024, 2048):
            _, B0 = run_config(N, 0.0, np.inf, (128,), 128, full_probes=False, ranges=False, fd_all=False)
            rows += state_rows(N, 0.0, np.inf, B0, None, part)
            for al in ALPHAS:
                _, R = run_config(N, LAM, al, (128,), 128, full_probes=False, ranges=False, fd_all=False)
                rows += state_rows(N, LAM, al, R, B0, part)
                pd.DataFrame(rows).to_csv(os.path.join(RES, f"real_{part}.csv"), index=False)
    df = pd.DataFrame(rows); df.to_csv(os.path.join(RES, f"real_{part}.csv"), index=False)
    return df


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "validate"
    if mode == "validate":
        validate()
    else:
        real(sys.argv[2] if len(sys.argv) > 2 else "main")
