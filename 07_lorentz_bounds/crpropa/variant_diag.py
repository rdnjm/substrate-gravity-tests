"""Item 1: decomposition of the profile deviance into spectrum (D_J), <Xmax> (D_X), sigma(Xmax) (D_S) and photon
penalty for each fit variant under the cascade; significance of the largest improvement over no lattice."""
import numpy as np, pandas as pd
from scipy.stats import chi2
rows, comp = [], []
for nm in ["EPOS", "SIB", "QGS", "lo19", "nosig", "xp1", "xm1"]:
    f = pd.concat([pd.read_csv(f"vc_variants/{nm}_{g}/fits.csv") for g in ("fine", "coarse")], ignore_index=True)
    f["k"] = f.log_a.fillna(-99.0).round(1)
    b = f.loc[f.groupby("k").D.idxmin()].set_index("k").sort_index()
    li = b.loc[-99.0]
    d = b.drop(-99.0)
    dmin = float((d.D - li.D).min()); kmin = float((d.D - li.D).idxmin())
    rows.append(dict(variant=nm, D_LI=li.D, D_J_LI=li.D_J, D_X_LI=li.D_X, D_S_LI=li.D_S, dD_min=dmin, at=kmin,
                     signif_sigma=float(np.sqrt(max(-dmin, 0.0))), p_improvement=float(chi2.sf(max(-dmin, 0.0), 1))))
    for k in (-0.5, -0.4, -0.3, -0.2, -0.1, 0.0, 0.1, 0.2):
        r = b.loc[k]
        comp.append(dict(variant=nm, log_a=k, dD=r.D - li.D, dD_J=r.D_J - li.D_J, dD_X=r.D_X - li.D_X, dD_S=r.D_S - li.D_S,
                         pen=r.pen, gamma=r.gamma, logR=r.logR, escale=r.escale, f_p=r.f_p, f_He=r.f_He, f_N=r.f_N, f_Si=r.f_Si, f_Fe=r.f_Fe))
R = pd.DataFrame(rows); Cm = pd.DataFrame(comp)
R.to_csv("chk2/variant_summary.csv", index=False); Cm.to_csv("chk2/variant_components.csv", index=False)
pd.set_option("display.width", 250)
print(R.round(3).to_string(index=False))
print(Cm[Cm.variant.isin(["EPOS", "lo19", "nosig", "xm1"])].round(2).to_string(index=False))
