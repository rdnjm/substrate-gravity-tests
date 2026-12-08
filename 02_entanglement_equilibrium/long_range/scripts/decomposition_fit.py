"""Least-squares local-profile fit of the first-law response (prereg_bookkeeping_decomposition.md).

Input: results/decomp_bumps_lam*_a*.npz written by scripts/decomposition_bumps.py (~36 min, 4 workers, N = 1024).
Output (results/): decomposition_fit.csv (pre-registered metrics + verdicts), decomposition_cv_by_width.csv,
decomposition_residual_zones.csv, decomposition_heldout_width2.csv, decomposition_profiles.csv.
Everything except decomposition_fit.csv is post hoc (labelled as such in reports/decomposition_note.md).
"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.append(os.path.join(HERE, "..", "src"))
RES = os.environ.get("RESULTS_DIR", os.path.join(HERE, "..", "results")); os.makedirs(RES, exist_ok=True)
import numpy as np, pandas as pd
import first_law_response as flr

N = 1024
CF = [(0.0, np.inf), (0.5, 3.25), (0.5, 3.5), (0.5, 3.75)]
LS = (16, 32, 64)


def load(lam, al):
    tag = "inf" if not np.isfinite(al) else f"{al:g}"
    return dict(np.load(os.path.join(RES, f"decomp_bumps_lam{lam:g}_a{tag}.npz")))


def block(ring, Z, l):
    """Bumps with centres in [A - l/4, B + l/4] (pre-registered window), restricted to the l-interval rows."""
    a, sites, rows, A_, B_ = ring.interval(l)
    keep = (Z["meta"][:, 1] >= A_ - l / 4 - 1e-9) & (Z["meta"][:, 1] <= B_ + l / 4 + 1e-9)
    rows64 = list(Z["rows"]); idx = np.array([rows64.index(r_) for r_ in rows])
    GA = Z["GA"][np.ix_(idx, idx)]; dG = Z["dGA"][keep][:, idx][:, :, idx]; meta = Z["meta"][keep]
    Sp = np.array([ring.dS(GA, d) for d in dG])
    inA = (ring.si >= a) & (ring.si < a + l) & (ring.sj >= a) & (ring.sj < a + l) & ~ring.wrap
    pr = {r_: n for n, r_ in enumerate(rows)}
    p = np.array([pr[x] for x in ring.j[inA]]); q = np.array([pr[x] for x in ring.k[inA]])
    T = dict(c=ring.c[inA], xm=ring.x0[inA], si=ring.si[inA] - a, sj=ring.sj[inA] - a, site=ring.r[inA] == 0, p=p, q=q)
    return dict(a=a, A=A_, B=B_, l=l, rows=rows, GA=GA, dG=dG, meta=meta, Sp=Sp, T=T)


def design(ring, b, ansatz):
    T = b["T"]; resp = b["dG"][:, T["p"], T["q"]] * T["c"]; M = len(resp)
    if ansatz == "mid":
        X = np.unique(T["xm"]); D = np.zeros((M, len(X))); np.add.at(D.T, np.searchsorted(X, T["xm"]), resp.T)
    else:  # site positions only: on-site term -> its site; bond -> half to each endpoint
        X = np.arange(b["l"], dtype=float) + b["a"]; D = np.zeros((M, b["l"]))
        w = np.where(T["site"], 1.0, 0.5)
        np.add.at(D.T, T["si"], w[:, None] * resp.T)
        nb = ~T["site"]; np.add.at(D.T, T["sj"][nb], 0.5 * resp[:, nb].T)
    return X, D, ring.beta(X, b["A"], b["B"])


def fit(ring, b, ansatz):
    X, D, bw = design(ring, b, ansatz); Sp, meta = b["Sp"], b["meta"]; sc = 2 * np.pi / ring.v
    nrm = np.linalg.norm
    R_BW = nrm(Sp - sc * D @ bw) / nrm(Sp)
    bfit = np.linalg.lstsq(D, Sp, rcond=None)[0]; R_in = nrm(Sp - D @ bfit) / nrm(Sp)
    cv = {}
    for w in np.unique(meta[:, 0]):
        tr, te = meta[:, 0] != w, meta[:, 0] == w
        bb = np.linalg.lstsq(D[tr], Sp[tr], rcond=None)[0]; cv[w] = nrm(Sp[te] - D[te] @ bb) / nrm(Sp[te])
        cv[f"svr_{w}"] = (lambda s: s[0] / s[-1])(np.linalg.svd(D[tr], compute_uv=False))
    met = dict(R_BW=R_BW, R_in=R_in, R_CV=float(np.mean([cv[w] for w in np.unique(meta[:, 0])])),
               cond=float(np.linalg.cond(D)), n_unknown=D.shape[1], n_bumps=len(Sp))
    return met, cv, (X, bfit / sc, bw)


def main():
    os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
    fitrows, cvrows, zrows, oosrows, profrows = [], [], [], [], []
    for cfg in CF:
        ring = flr.Ring(N, *cfg); Z = load(*cfg)
        a64, _, rows64, A64, B64 = ring.interval(64)
        dG2 = ring.dGamma(ring.bump_scale((A64 + B64) / 2, 2.0, "mid"), rows64)   # held-out width-2 centred bump
        for l in LS:
            b = block(ring, Z, l); prof = {}
            for ans in ("mid", "site"):
                met, cv, pr = fit(ring, b, ans); prof[ans] = pr
                fitrows.append(dict(lam=cfg[0], alpha=cfg[1], l=l, ansatz=ans, **met))
                for w in (1.0, 1.5, 2.5):
                    cvrows.append(dict(lam=cfg[0], alpha=cfg[1], l=l, ansatz=ans, held_out_width=w,
                                       R_test=cv[w], train_sv_ratio=cv[f"svr_{w}"]))
                X, bf, bw = pr
                for x_, f_, w_ in zip(X, bf, bw):
                    profrows.append(dict(lam=cfg[0], alpha=cfg[1], l=l, ansatz=ans, x=x_, x_rel=(x_ - b["A"]) / l,
                                         beta_fit=f_, beta_BW=w_))
            # where the BW residual sits (mid placement)
            T = b["T"]; resp = b["dG"][:, T["p"], T["q"]] * T["c"]
            Kbw = (2 * np.pi / ring.v) * (resp * ring.beta(T["xm"], b["A"], b["B"])).sum(1); res = b["Sp"] - Kbw
            u = np.minimum(b["meta"][:, 1] - b["A"], b["B"] - b["meta"][:, 1])
            for zone, m in [("outside A", u < 0), ("within 3 sites of edge", (u >= 0) & (u < 3)), ("interior", u >= 3)]:
                zrows.append(dict(lam=cfg[0], alpha=cfg[1], l=l, zone=zone, n_bumps=int(m.sum()),
                                  frac_resid_sq=np.sum(res[m] ** 2) / np.sum(res ** 2),
                                  rel_resid=np.linalg.norm(res[m]) / np.linalg.norm(b["Sp"][m])))
            # held-out width-2 centred bump (the configuration in which the excess was found and confirmed)
            idx = np.array([list(rows64).index(r_) for r_ in b["rows"]]); d = dG2[np.ix_(idx, idx)]
            Sp2 = ring.dS(b["GA"], d); r2 = d[T["p"], T["q"]] * T["c"]; sc = 2 * np.pi / ring.v
            Xm, bm, _ = prof["mid"]; Xs, bs, _ = prof["site"]
            oosrows.append(dict(lam=cfg[0], alpha=cfg[1], l=l,
                                excess_BW=Sp2 / (sc * np.sum(r2 * ring.beta(T["xm"], b["A"], b["B"]))) - 1,
                                resid_after_mid_fit=Sp2 / (sc * np.sum(r2 * bm[np.searchsorted(Xm, T["xm"])])) - 1,
                                resid_after_site_fit=Sp2 / (sc * np.sum(r2 * 0.5 * (bs[T["si"]] + bs[T["sj"]]))) - 1))
        print(cfg, "done", flush=True)
    fd = pd.DataFrame(fitrows)
    ref = fd[fd.lam == 0].set_index(["l", "ansatz"]).R_CV
    fd["threshold_local"] = [max(2 * ref[(r.l, r.ansatz)], 0.1 * r.R_BW) for r in fd.itertuples()]
    fd["threshold_nonlocal"] = 0.5 * fd.R_BW
    fd["verdict"] = ["reference" if r.lam == 0 else "local reweighting" if r.R_CV <= r.threshold_local
                     else "non-local" if r.R_CV >= r.threshold_nonlocal else "mixed" for r in fd.itertuples()]
    fd.to_csv(os.path.join(RES, "decomposition_fit.csv"), index=False)
    pd.DataFrame(cvrows).to_csv(os.path.join(RES, "decomposition_cv_by_width.csv"), index=False)
    pd.DataFrame(zrows).to_csv(os.path.join(RES, "decomposition_residual_zones.csv"), index=False)
    pd.DataFrame(oosrows).to_csv(os.path.join(RES, "decomposition_heldout_width2.csv"), index=False)
    pd.DataFrame(profrows).to_csv(os.path.join(RES, "decomposition_profiles.csv"), index=False)


if __name__ == "__main__":
    main()
