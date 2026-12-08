"""Summaries for v7 runs: per-(N, mode) mean +/- SE over seeds and paired mode differences."""
import numpy as np, pandas as pd

def se(x):
    x = np.asarray(x, float); x = x[np.isfinite(x)]
    return x.std(ddof=1) / np.sqrt(len(x)) if len(x) > 1 else np.nan

def add_derived(df):
    df = df.copy()
    df["rE"] = (df.A_plus - df.A_zero) / (df.A_plus + df.A_zero)        # energy specificity, [-1, 1]
    df["rOdd"] = df.odd_abs / (0.5 * (df.A_plus + df.A_minus))         # odd fraction of response
    return df

STATS = ["A_plus", "A_zero", "A_minus", "rE", "rOdd", "odd_signed", "near_signed_plus",
         "near_signed_minus", "loc_r_plus", "loc_r_zero", "loc_D_plus", "stab_I", "e_density",
         "frac_capped", "mean_I", "legacy_kick", "legacy_nokick", "infid_plus"]
ENERGY_STATS = {"A_plus", "A_zero", "A_minus", "rE", "rOdd", "odd_signed", "near_signed_plus",
                "near_signed_minus", "loc_r_plus", "loc_r_zero", "loc_D_plus", "infid_plus"}

def summarize(df):
    out = []
    for (N, mode), g in df.groupby(["N", "mode"]):
        gh = g[g.all_hit]
        r = dict(N=N, mode=mode, n_seeds=len(g), n_hit=len(gh))
        for s in STATS:
            src = gh if s in ENERGY_STATS else g
            r[s] = src[s].mean(); r[s + "_se"] = se(src[s])
        out.append(r)
    return pd.DataFrame(out)

def paired(df, a, b, stats=("rE", "A_plus", "loc_r_plus", "stab_I", "e_density")):
    out = []
    for N, g in df.groupby("N"):
        A = g[g["mode"] == a].set_index("seed"); B = g[g["mode"] == b].set_index("seed")
        for s in stats:
            if s in ENERGY_STATS:
                ok = A.index.intersection(B.index)[(A.all_hit & B.all_hit).reindex(A.index.intersection(B.index)).values]
            else:
                ok = A.index.intersection(B.index)
            d = (A.loc[ok, s] - B.loc[ok, s]).values
            m, e = np.nanmean(d), se(d)
            out.append(dict(N=N, comparison=f"{a} - {b}", stat=s, n=len(d), mean=m, se=e, z=m / e if e > 0 else np.nan))
    return pd.DataFrame(out)
