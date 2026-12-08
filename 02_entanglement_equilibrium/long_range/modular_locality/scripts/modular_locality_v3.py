"""Locality test v3 (docs/preregistrations/prereg_modular_locality_v3.md, written before any kernel below was computed).

Reuses modular_locality_test.py (v2) unchanged: exact kernels, BKM analysis, gates, verdicts, range classes.
Adds: grid lambda in {0.25, 1.0} x alpha in {3.25, 3.5, 3.75} and lambda = 0.5 x alpha in {3.0, 3.9}; N = 1024;
l = 16, 32, 64; centred-bump probe only; a planted-signal check per configuration at l = 32 (8 cases); and the
Hilbert-Schmidt (Frobenius) phi as a secondary report.
Usage (from scripts/): python modular_locality_v3.py   -> RESULTS_DIR/real_v3.csv, planted_v3.csv, v3_summary.txt
"""
import os, sys, time, json
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np, pandas as pd
import modular_locality_test as mt
import mlt_core as mc
import free_fermion_first_law as ffl            # noqa: F401  (imported by mt; keeps the path explicit)
import first_law_response as flr

N = 1024
CONFIGS = [(0.25, 3.25), (0.25, 3.5), (0.25, 3.75), (1.0, 3.25), (1.0, 3.5), (1.0, 3.75), (0.5, 3.0), (0.5, 3.9)]
LS = (16, 32, 64)
RES = mt.RES


def hs_parts(A):
    """Hilbert-Schmidt (Frobenius) decomposition of Delta W onto the local subspace (secondary metric)."""
    met = mc.Metric("frob")
    W = A["dW"] + A["Wbw"]
    _, loc, perp, _, _ = mc.project(met, A["E"], A["dW"])
    nW = met.norm(W)
    return dict(mu=met.norm(A["dW"]) / nW, mu_loc=met.norm(loc) / nW, mu_perp=met.norm(perp) / nW)


def planted_check(lam, al, B0l, ring0_met, l=32):
    """v2 planted construction for one configuration (8 cases)."""
    ringA = flr.Ring(N, lam, al)
    dGm, metam = mt.probes(N, lam, al, 64, ringA)                    # full probe set (needed for the reviewer case)
    dG, meta = mt.sub_block(ringA, 64, l, dGm, metam)
    isb = np.array([m[0] == "bump" for m in meta])
    WbwA, X, beta, E, T = mc.bw_kernel(ringA, l)
    Kbw_b = mc.pairing(WbwA, dG[isb])
    cases = [("edge", "none", 0.0), ("interior", "none", 0.0), ("random", "none", 0.0),
             ("edge", "N1", 0.1), ("edge", "N1", 1.0), ("edge", "N3", 0.1), ("edge", "N3", 1.0), ("edge", "N4", "reviewer")]
    rows = []
    for prof, cls, rho in cases:
        g = mt.local_profile(X, T["A"], T["B"], l, prof)
        Dl = (2 * np.pi / ringA.v) * np.tensordot(beta * g, E, axes=1)
        if cls == "none":
            Nk = np.zeros_like(Dl); eta = 0.0
        else:
            Nk = mt.planted_nonlocal(ringA, l, cls, 0); Nk = Nk / ring0_met.norm(Nk)
            eta = (0.03 * np.linalg.norm(Kbw_b) / np.linalg.norm(mc.pairing(Nk, dG[isb]))) if rho == "reviewer" \
                else rho * ring0_met.norm(Dl)
        plant = Dl + eta * Nk
        Wt = WbwA + plant
        U, om = mt.metric_from_kernel(Wt)
        A = mt.analyse(ringA, l, Wt, U, om, None)
        kx = mt.kernel_excess(A, B0l)
        metT = mc.Metric("bkm", U, om)
        _, _, pperp, _, _ = mc.project(metT, E, plant)
        phi_true = metT.norm(pperp) / metT.norm(plant)
        ok = abs(kx["phi"] - phi_true) <= 0.02 + 0.1 * phi_true
        rows.append(dict(lam=lam, alpha=al, l=l, profile=prof, cls=cls, rho=rho, phi_true=phi_true, phi=kx["phi"],
                         recovered=bool(ok), verdict=mt.verdict(kx["phi"])))
    df = pd.DataFrame(rows)
    nn = df[df.cls != "none"]
    passed = (nn.recovered.sum() >= 4) \
        and (df[df.cls == "none"].verdict == "local reweighting").all() \
        and nn[nn.rho == "reviewer"].verdict.isin(["mixed", "non-local"]).all()
    return df, bool(passed)


if __name__ == "__main__":
    t0 = time.time()
    _, B0 = mt.run_config(N, 0.0, np.inf, LS, 64, full_probes=False, ranges=True, fd_all=False)
    K0 = mt.exact_kernel(N, 0.0, np.inf, 32)
    met0 = mc.Metric("bkm", K0["U"], K0["om"])
    hs0 = {l: hs_parts(B0[l]) for l in LS}
    rows = mt.state_rows(N, 0.0, np.inf, B0, None, "v3")
    for r in rows:
        h = hs0[r["l"]]; r.update(hs_mu=h["mu"], hs_mu_perp=h["mu_perp"])
    mt.log("baseline done", f"{time.time() - t0:.0f}s")
    planted, summ = [], []
    for lam, al in CONFIGS:
        pdf, ok = planted_check(lam, al, B0[32], met0)
        pdf["config_validated"] = ok; planted.append(pdf)
        pd.concat(planted).to_csv(os.path.join(RES, "planted_v3.csv"), index=False)
        mt.log("planted", lam, al, "validated" if ok else "NOT validated", f"{time.time() - t0:.0f}s")
        _, R = mt.run_config(N, lam, al, LS, 64, full_probes=False, ranges=True, fd_all=False)
        new = mt.state_rows(N, lam, al, R, B0, "v3")
        D90s = {}
        for r in new:
            h = hs_parts(R[r["l"]]); h0 = hs0[r["l"]]
            Da = h["mu"] ** 2 - h0["mu"] ** 2; Dp = h["mu_perp"] ** 2 - h0["mu_perp"] ** 2
            r.update(hs_mu=h["mu"], hs_mu_perp=h["mu_perp"], hs_phi=np.sqrt(max(Dp, 0) / Da) if Da > 0 else np.nan,
                     validated=ok)
            D90s[r["l"]] = r.get("D90", np.nan)
        rc = mt.range_class(D90s)
        for r in new: r["range_class"] = rc
        rows += new
        pd.DataFrame(rows).to_csv(os.path.join(RES, "real_v3.csv"), index=False)
        line = (f"lam {lam} alpha {al}: validated={ok}; " + "; ".join(
            f"l={r['l']} phi={r['phi']:.3f} [{r['verdict']}] hs_phi={r['hs_phi']:.3f}" for r in new) + f"; range {rc}")
        summ.append(line); mt.log(line, f"{time.time() - t0:.0f}s")
        open(os.path.join(RES, "v3_summary.txt"), "w").write("\n".join(summ) + "\n")
    mt.log("all done", f"{time.time() - t0:.0f}s")
