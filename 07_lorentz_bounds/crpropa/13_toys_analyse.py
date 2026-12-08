#!/usr/bin/env python3
"""Analyse simulated-data fits from 12_toys.py.

    python 13_toys_analyse.py --toys toys/toys_d10.csv [--check toys/toys_d50_check.csv] --profile <real profile.csv>
                              --out toys

Outputs (in --out):
  toys_crossings.csv    per no-lattice pseudo-dataset: crossing of Delta = 3.84 (interpolated, persistent)
  toys_calibration.csv  per lattice truth a0: false-exclusion rate P(t >= 3.84), P(q >= 3.84), 95th percentiles
  toys_summary.json     the numbers quoted in the paper
  toys_check.csv        paired comparison of reduced (dD<10) and wide (dD<50) model sets, if --check given
"""
import argparse, json, os
import numpy as np
import pandas as pd

THR = 3.84


def crossing(prof):
    """prof: Series Delta indexed by grain key (LI = -99 excluded). Persistent crossing, linear interpolation."""
    p = prof.drop(index=-99.0, errors="ignore").sort_index()
    x, y = p.index.values, p.values
    above = y >= THR
    if above.all():
        return x[0]                                    # excluded everywhere on the grid (bound at or below grid start)
    if not above[-1]:
        return np.nan                                  # not excluded at the top of the grid
    j = np.where(~above)[0][-1]                        # last allowed point; all later points excluded
    return x[j] + (THR - y[j]) * (x[j + 1] - x[j]) / (y[j + 1] - y[j])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--toys", required=True); ap.add_argument("--check", default=None)
    ap.add_argument("--profile", required=True, help="real-data profile (fits_union-based) with columns log_a, D")
    ap.add_argument("--out", default="toys")
    a = ap.parse_args()
    T = pd.read_csv(a.toys)
    T["Delta"] = T.D - T.groupby(["hyp", "toy"]).D.transform("min")
    summ = {}

    # real-data crossing on the same grid (LI + -1.5..0.5)
    R = pd.read_csv(a.profile)
    R["k"] = R.log_a.fillna(-99.0).round(1)
    R = R[R.k.isin(sorted(T.k.unique()))]
    R["Delta"] = R.D - R.D.min()
    summ["observed_crossing_same_grid"] = float(crossing(R.set_index("k").Delta))

    # 1. expected crossing under the no-lattice truth
    li = T[T.hyp == "li"]
    cr = li.groupby("toy").apply(lambda g: crossing(g.set_index("k").Delta)).rename("crossing").reset_index()
    cr.to_csv(os.path.join(a.out, "toys_crossings.csv"), index=False)
    c = cr.crossing.dropna().values
    summ["li_ntoy"] = int(len(cr)); summ["li_n_not_excluded_at_grid_top"] = int(cr.crossing.isna().sum())
    summ["li_crossing_quantiles"] = {q: float(np.quantile(c, q)) for q in (0.025, 0.16, 0.5, 0.84, 0.975)}
    summ["observed_crossing_rank"] = float(np.mean(c <= summ["observed_crossing_same_grid"]))

    # 2. calibration at lattice truths
    rows = []
    for h, g in T[T.hyp != "li"].groupby("hyp"):
        a0 = round(float(h), 1)
        per = []
        for t, gt in g.groupby("toy"):
            s = gt.set_index("k").Delta
            tval = float(s.loc[a0])
            khat = float(s.idxmin())
            ahat = -np.inf if khat == -99.0 else khat
            qval = tval if ahat <= a0 + 1e-9 else 0.0
            per.append((t, tval, qval, ahat))
        P = pd.DataFrame(per, columns=["toy", "t", "q", "a_hat"])
        P.to_csv(os.path.join(a.out, f"toys_t_{h}.csv"), index=False)
        rows.append(dict(a0=a0, ntoy=len(P), P_t_ge_thr=float(np.mean(P.t >= THR)), P_q_ge_thr=float(np.mean(P.q >= THR)),
                         t95=float(np.quantile(P.t, 0.95)), q95=float(np.quantile(P.q, 0.95)),
                         frac_ahat_LI=float(np.mean(~np.isfinite(P.a_hat)))))
    cal = pd.DataFrame(rows).sort_values("a0")
    cal.to_csv(os.path.join(a.out, "toys_calibration.csv"), index=False)
    summ["calibration"] = cal.to_dict(orient="records")

    # 3. paired check of the reduced model set
    if a.check:
        Cw = pd.read_csv(a.check)
        m = Cw.merge(T[["hyp", "toy", "k", "D"]], on=["hyp", "toy", "k"], suffixes=("_wide", "_red"))
        m["dD"] = m.D_red - m.D_wide
        Cw["Delta"] = Cw.D - Cw.groupby(["hyp", "toy"]).D.transform("min")
        mm = Cw.merge(T[["hyp", "toy", "k", "Delta"]], on=["hyp", "toy", "k"], suffixes=("_wide", "_red"))
        mm["dDelta"] = mm.Delta_red - mm.Delta_wide
        mm.to_csv(os.path.join(a.out, "toys_check.csv"), index=False)
        summ["check"] = dict(n_pairs=int(len(m)), n_toys=int(Cw.groupby(["hyp", "toy"]).ngroups),
                             D_red_minus_wide_max=float(m.dD.max()), D_red_minus_wide_min=float(m.dD.min()),
                             Delta_diff_maxabs=float(mm.dDelta.abs().max()),
                             Delta_diff_maxabs_where_Delta_lt10=float(mm[mm.Delta_wide < 10].dDelta.abs().max()))
    json.dump(summ, open(os.path.join(a.out, "toys_summary.json"), "w"), indent=1)
    print(json.dumps(summ, indent=1))


if __name__ == "__main__":
    main()
