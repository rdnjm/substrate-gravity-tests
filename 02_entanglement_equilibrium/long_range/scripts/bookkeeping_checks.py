"""Bookkeeping checks A/B (prereg_bookkeeping_decomposition.md): bump rule x placement rule for the long-range excess.

Output (results/): bookkeeping_checks.csv (all combinations + exploratory inside-only placements),
bookkeeping_fragility.csv (pre-registered F, sign, exponent per combination), bookkeeping_exploratory.csv (post hoc).
Runtime ~2 min on 6 cores.
"""
import os, sys, warnings
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.append(os.path.join(HERE, "..", "src"))
RES = os.environ.get("RESULTS_DIR", os.path.join(HERE, "..", "results")); os.makedirs(RES, exist_ok=True)
import numpy as np, pandas as pd
import first_law_response as flr
warnings.filterwarnings("ignore")

LS = [16, 24, 32, 48, 64, 96, 128]; LF = [32, 64, 128]; LP = [32, 48, 64, 96, 128]
BUMPS = ["mid", "end", "smear", "crit"]; PLACE = ["mid", "split", "smear"]
MATCHED = [("end", "split"), ("smear", "smear"), ("crit", "split")]
CF = ((0.0, np.inf), (0.5, 3.25), (0.5, 3.5), (0.5, 3.75))


def slope(e):
    return -np.polyfit(np.log(LP), np.log(np.abs(e.loc[LP])), 1)[0]


def main():
    os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
    recs, recs2 = [], []
    for lam, a in CF:
        ring = flr.Ring(1024, lam, a)
        _, _, _, A_, B_ = ring.interval(16); xc = (A_ + B_) / 2          # all intervals share the centre
        for br in BUMPS:
            dc = ring.bump_scale(xc, 2.0, br); dG = ring.dGamma(dc); tr = ring.c * ring.term_response(dG)
            site = ring.r == 0; bal = np.zeros(ring.N)                    # local detuning diagnostic
            np.add.at(bal, ring.si[~site], 0.5 * dc[~site]); np.add.at(bal, ring.sj[~site], 0.5 * dc[~site])
            detune = np.max(np.abs(dc[site] - bal)) / ring.h
            for l in LS:
                a0, sites, rows, A_, B_ = ring.interval(l)
                dS = ring.dS(ring.G[np.ix_(rows, rows)], dG[np.ix_(rows, rows)])
                for pr_ in PLACE:
                    dK = (2 * np.pi / ring.v) * np.sum(ring.placement_weights(l, pr_) * tr)
                    recs.append(dict(lam=lam, alpha=a, bump=br, place=pr_, l=l, dS=dS, dK=dK, r=(dS - dK) / dK, detune=detune))
                inA = lambda s: (s >= a0) & (s < a0 + l)
                both = inA(ring.si) & inA(ring.sj) & ~ring.wrap
                for pr_ in ("split", "smear"):                                # exploratory: operators of A only
                    w_ = np.where(both, ring.placement_weights(l, pr_), 0.0); dK = (2 * np.pi / ring.v) * np.sum(w_ * tr)
                    recs2.append(dict(lam=lam, alpha=a, bump=br, place=pr_ + "_in", l=l, dS=dS, dK=dK, r=(dS - dK) / dK, detune=detune))
                w_cross = np.where(~both & (inA(ring.si) | inA(ring.sj)), ring.placement_weights(l, "split"), 0.0)
                recs2.append(dict(lam=lam, alpha=a, bump=br, place="cross_only_split", l=l, dS=dS,
                                  dK=(2 * np.pi / ring.v) * np.sum(w_cross * tr), r=np.nan, detune=detune))
        print((lam, a), "done", flush=True)
    bk = pd.DataFrame(recs); b2 = pd.DataFrame(recs2)
    allb = pd.concat([bk, b2], ignore_index=True)
    base = allb[allb.lam == 0].set_index(["bump", "place", "l"]).r
    allb["excess"] = allb.r - [base[(b_, p_, l)] for b_, p_, l in zip(allb.bump, allb.place, allb.l)]
    allb.to_csv(os.path.join(RES, "bookkeeping_checks.csv"), index=False)

    rows_, rows3 = [], []
    for a in (3.25, 3.5, 3.75):
        d = allb[(allb.lam == 0.5) & (allb.alpha == a)].set_index(["bump", "place", "l"]).excess
        ref = d.loc[("mid", "mid")]; p_ref = slope(ref)
        for b_ in BUMPS:
            for p_ in PLACE + ["split_in", "smear_in"]:
                e = d.loc[(b_, p_)]
                rec = dict(alpha=a, bump=b_, place=p_, F=float(np.max(np.abs(e.loc[LF] / ref.loc[LF] - 1))),
                           sign_kept=bool((np.sign(e.loc[LF]) == np.sign(ref.loc[LF])).all()),
                           p=slope(e) if (np.sign(e.loc[LP]) == np.sign(e.loc[LP].iloc[0])).all() else np.nan, p_ref=p_ref)
                if p_.endswith("_in"):
                    rows3.append(rec)
                else:
                    rec["role"] = "reference" if (b_, p_) == ("mid", "mid") else "matched" if (b_, p_) in MATCHED else "unmatched"
                    rows_.append(rec)
    FT = pd.DataFrame(rows_)
    for a in (3.25, 3.5, 3.75):
        m = FT[(FT.alpha == a) & (FT.role == "matched")]
        worst, flip = m.F.max(), not m.sign_kept.all(); pdev = np.nanmax(np.abs(m.p - m.p_ref).fillna(9))
        FT.loc[FT.alpha == a, "verdict"] = ("accounting" if (worst > 0.5 or flip) else
                                            "robust" if (worst <= 0.3 and pdev <= 0.2) else "partly")
    FT.to_csv(os.path.join(RES, "bookkeeping_fragility.csv"), index=False)
    pd.DataFrame(rows3).to_csv(os.path.join(RES, "bookkeeping_exploratory.csv"), index=False)


if __name__ == "__main__":
    main()
