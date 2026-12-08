"""Evaluate the preregistered power criteria PV0-PV4 (prereg_modular_locality.md v2) from planted_signal_validation.csv."""
import json
import numpy as np, pandas as pd

THR = (0.2, 0.5)


def verdict(phi):
    if not np.isfinite(phi): return "no lambda-induced discrepancy"
    return "local reweighting" if phi <= THR[0] else ("non-local" if phi >= THR[1] else "mixed")


def range_class(D90s):
    d16, d32, d64 = (D90s.get(16, np.nan), D90s.get(32, np.nan), D90s.get(64, np.nan))
    if not np.all(np.isfinite([d16, d32, d64])): return "unresolved"
    if d64 <= 8 and d64 <= d16 + 2: return "fixed lattice range"
    if d32 >= 8 and d64 >= 16: return "growing with l"
    return "intermediate"


def evaluate(df):
    out = {}
    rt = df[df.rt_dphi.notna()]
    out["PV0_n"] = len(rt)
    out["PV0_max_dphi"] = float(rt.rt_dphi.max())
    out["PV0_max_Werr"] = float(rt.rt_Werr.max())
    out["PV0_pass"] = bool((rt.rt_dphi <= 1e-3).all() and (rt.rt_Werr <= 1e-30).all())
    nl = df[df.cls.isin(["N1", "N2", "N3", "N4"]) & (df.rho != "reviewer")].copy()
    ok = np.abs(nl.phi - nl.phi_true) <= 0.02 + 0.1 * nl.phi_true
    out["PV1_n"] = len(nl); out["PV1_ok"] = int(ok.sum()); out["PV1_frac"] = float(ok.mean())
    out["PV1_max_abs_err"] = float(np.abs(nl.phi - nl.phi_true).max())
    out["PV1_pass"] = bool(ok.mean() >= 0.95)
    nul = df[df.cls == "none"]
    out["PV2_n"] = len(nul); out["PV2_local"] = int((nul.verdict == "local reweighting").sum())
    out["PV2_pass"] = bool(out["PV2_local"] >= out["PV2_n"] - 1)
    far = nl[(np.abs(nl.phi_true - THR[0]) > 0.03) & (np.abs(nl.phi_true - THR[1]) > 0.03)]
    agree = far.verdict == far.verdict_true
    rev = df[df.rho == "reviewer"]
    out["PV3_n"] = len(far); out["PV3_agree"] = int(agree.sum()); out["PV3_frac"] = float(agree.mean())
    out["PV3_rev_n"] = len(rev); out["PV3_rev_flagged"] = int(rev.verdict.isin(["non-local", "mixed"]).sum())
    out["PV3_pass"] = bool(agree.mean() >= 0.9 and out["PV3_rev_flagged"] >= 0.95 * len(rev))
    rg = df[df.D90.notna()] if "D90" in df else df.iloc[:0]
    cls_out = []
    want = {"N1": "fixed lattice range", "N2": "fixed lattice range", "N3": "growing with l", "N4": "growing with l"}
    for (c, rho), g in rg.groupby(["cls", "rho"]):
        d = {int(r.l): r.D90 for r in g.itertuples()}
        rc = range_class(d)
        cls_out.append(dict(cls=c, rho=rho, D90_16=d.get(16), D90_32=d.get(32), D90_64=d.get(64), range_class=rc,
                            expected=want[c], correct=rc == want[c]))
    rc = pd.DataFrame(cls_out)
    out["PV4_n"] = len(rc); out["PV4_correct"] = int(rc.correct.sum()) if len(rc) else 0
    out["PV4_pass"] = bool(len(rc) == 8 and out["PV4_correct"] >= 7)
    # probe-level capture (reported only)
    cap = df[df.cls.isin(["N1", "N2", "N3", "N4"])].groupby("cls").probe_capture_kappa.agg(["median", "min", "max"])
    return out, rc, cap
