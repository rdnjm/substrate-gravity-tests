"""
r_c dependence of the allowed heating cutoffs for local per-atom (D2) noise (added 3 Dec 2026, review finding M1 of
the information-noise slice). heating_cutoff.py reports the cutoffs at r_c = 100 nm only; the model-B (independent
per-atom) cutoffs depend on r_c through the required suppression X(r_c), and the model-A cutoffs depend on r_c both
through X and through x = w_c r_c / c_s. This script evaluates the same functions (heating_cutoff.fc_model_A,
fc_model_B and the benchmark X(r_c) from nonint_checks.x_r1) on the pre-registered grid r_c = 1 nm ... 1 mm and
writes heating_cutoff_rc_scan.csv. No physics or inputs are changed.
"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import csv
import numpy as np
import nonint_checks as nc
import heating_cutoff as hc

RC_TARGETS = [1e-9, 3e-9, 1e-8, 3e-8, 1e-7, 3e-7, 1e-6, 1e-5, 1e-4, 1e-3]

if __name__ == "__main__":
    out = os.environ.get("RESULTS_DIR", HERE)
    rows = []
    for name, b in hc.BENCH.items():
        Xall = b["X"]()
        for rt in RC_TARGETS:
            i = int(np.argmin(abs(np.log(nc.RC) - np.log(rt)))); rc = float(nc.RC[i]); X = float(Xall[i])
            fa_s, fa_l = hc.fc_model_A(X, rc, "sharp"), hc.fc_model_A(X, rc, "lor")
            fb_s = [hc.fc_model_B(X, t, "sharp") for t in b["thetaD"]]
            fb_l = [hc.fc_model_B(X, t, "lor") for t in b["thetaD"]]
            rows.append(dict(benchmark=name, r_c_m=rc, X=X, A_sharp_Hz=fa_s, A_lorentz_Hz=fa_l,
                             B_sharp_Hz_min=min(fb_s), B_sharp_Hz_max=max(fb_s),
                             B_lorentz_Hz_min=min(fb_l), B_lorentz_Hz_max=max(fb_l)))
    print("Allowed cutoff for local per-atom (D2) noise vs r_c (GHz unless stated)")
    print(f"{'benchmark':30s} {'r_c':>9s} {'X':>9s} {'A sharp':>10s} {'A Lor.':>10s} {'B sharp':>14s} {'B Lor.':>14s}")
    for r in rows:
        print(f"{r['benchmark']:30s} {r['r_c_m']:9.2e} {r['X']:9.3g} {r['A_sharp_Hz']/1e9:10.4g} {r['A_lorentz_Hz']/1e9:10.4g} "
              f"{r['B_sharp_Hz_min']/1e9:6.3g}-{r['B_sharp_Hz_max']/1e9:<6.3g} {r['B_lorentz_Hz_min']/1e9:6.3g}-{r['B_lorentz_Hz_max']/1e9:<6.3g}")
    print("\nStrictest benchmark at each r_c (minimum allowed cutoff over Earth and cryostat):")
    for rt in sorted({r["r_c_m"] for r in rows}):
        rr = [r for r in rows if r["r_c_m"] == rt]
        print(f"  r_c = {rt:8.2e} m: A sharp {min(r['A_sharp_Hz'] for r in rr)/1e9:.3g} GHz, A Lorentzian "
              f"{min(r['A_lorentz_Hz'] for r in rr)/1e6:.3g} MHz;  B sharp {min(r['B_sharp_Hz_min'] for r in rr)/1e9:.3g} GHz, "
              f"B Lorentzian {min(r['B_lorentz_Hz_min'] for r in rr)/1e9:.3g} GHz")
    path = os.path.join(out, "heating_cutoff_rc_scan.csv")
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    print("saved heating_cutoff_rc_scan.csv")
