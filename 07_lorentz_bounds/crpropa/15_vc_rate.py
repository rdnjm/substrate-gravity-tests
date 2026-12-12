#!/usr/bin/env python3
"""Vacuum-emission rate for N -> N gamma with the parton-composite lattice dispersion (7 Dec 2026).

    python 15_vc_rate.py --out results_vc

Tree-level QED, collinear (infinite-momentum-frame) limit, each particle with its momentum-dependent effective mass
M^2(p) = m^2 - xi S p^4. The energy-conserving delta function fixes kappa^2 = y(1-y) Q(y) with
    Q(y) = xi p^4 [S_gamma y^3 + S_p((1-y)^3 - 1)] - m_p^2 y/(1-y)          (Q > 0 <=> above threshold),
and the photon-emission light-cone wavefunction of a massive spin-1/2 charge gives
    dGamma/dy = alpha [ (1+(1-y)^2) y(1-y) Q + y^4 m_p^2 ] / (2 E y^2 (1-y)) * G_D(|t|)^2,   |t| = xi S_gamma y^4 p^4.
Proton structure: dipole form factor G_D = (1+|t|/0.71 GeV^2)^-2 in place of F1 (F1 >= G_D), no inelastic channels,
no Pauli term: a LOWER estimate of the rate. Checks: m -> 0 without LIV gives the Weizsaecker-Williams spectrum;
far above threshold Gamma ~ alpha xi E^3 (dimension-6 vacuum Cherenkov scaling).
Outputs (P = E/E_th, independent of a; rates quoted at a = l_P scale as Gamma ~ a^(1/2) at fixed P):
  vc_rates.csv      Gamma, mean free path, energy-loss length vs P
  vc_cascade.csv    cascade (y from dGamma/dy) vs fixed-y* prescription: final nucleon energy, photon energies
  vc_tables.npz     P grid, y grid, normalised CDFs of dGamma/dy (for the kit's 'rate' cooling mode)
"""
import argparse, os
import numpy as np, pandas as pd
from scipy.optimize import minimize_scalar, brentq
from scipy.integrate import quad

ALPHA = 1 / 137.035999; MP = 938.272e6; SP, SG = 0.546e-2, 76.9e-2; HBARC = 1.97326980e-7
XI_LP = 1 / (12 * 1.22089e28 ** 2); MPC = 3.0857e22
D = lambda y: SG * y ** 3 + SP * ((1 - y) ** 3 - 1)
F = lambda y: (y / (1 - y)) / D(y) if D(y) > 0 else np.inf
_r = minimize_scalar(F, bounds=(0.3, 0.95), method="bounded", options={"xatol": 1e-12})
YSTAR, F0 = _r.x, _r.fun
PTH_LP = (F0 * MP ** 2 / XI_LP) ** 0.25
GD2 = lambda t: (1 + t / 0.71e18) ** -4


def dGdy(y, P, E):
    X = F0 * P ** 4; Q = MP ** 2 * (X * D(y) - y / (1 - y))
    if Q <= 0:
        return 0.0
    return ALPHA * ((1 + (1 - y) ** 2) * y * (1 - y) * Q + y ** 4 * MP ** 2) / (2 * E * y ** 2 * (1 - y)) * GD2(MP ** 2 * X * SG * y ** 4)


def window(P):
    X = F0 * P ** 4; g = lambda y: X * D(y) - y / (1 - y)
    if g(YSTAR) <= 0:
        return None
    lo = brentq(g, 1e-6, YSTAR) if g(1e-6) < 0 else 1e-6
    hi = brentq(g, YSTAR, 1 - 1e-12) if g(1 - 1e-12) < 0 else 1 - 1e-12
    return lo, hi


def rates(P, log_a=0.0):
    E = P * PTH_LP * 10 ** (-0.5 * log_a); w = window(P)
    if w is None:
        return 0.0, 0.0
    G = quad(lambda y: dGdy(y, P, E), *w, limit=200, points=[YSTAR])[0]
    Gy = quad(lambda y: y * dGdy(y, P, E), *w, limit=200, points=[YSTAR])[0]
    return G, Gy


def tables(Pg, yg):
    c = []
    for P in Pg:
        f = np.array([dGdy(y, P, P * PTH_LP) for y in yg])
        cc = np.concatenate([[0], np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(yg))]); c.append(cc / cc[-1])
    return np.array(c)


def _exact_cdf(P, cache={}):
    k = round(P, 6)
    if k not in cache:
        w = window(P); y = np.linspace(w[0], w[1], 20001)[1:-1]
        f = np.array([dGdy(v, P, P * PTH_LP) for v in y]) if False else _dGdy_vec(y, P)
        c = np.concatenate([[0], np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(y))]); cache[k] = (c / c[-1], y)
    return cache[k]


def _dGdy_vec(y, P):
    X = F0 * P ** 4; Q = MP ** 2 * (X * D(y) - y / (1 - y))
    out = ALPHA * ((1 + (1 - y) ** 2) * y * (1 - y) * Q + y ** 4 * MP ** 2) / (2 * P * PTH_LP * y ** 2 * (1 - y)) * GD2(MP ** 2 * X * SG * y ** 4)
    return np.where(Q > 0, out, 0.0)


def cascade(P0, Pg, yg, cdfs, rng, n):
    """Monte Carlo cascade; each photon fraction is drawn from the exact dGamma/dy at the current energy (corrected
    7 Dec 2026: an earlier version sampled the tabulated spectrum at the next grid energy, biasing E_final low by up
    to 0.035 E_th at P0 = 1.5)."""
    Pf, Eg, ng = np.empty(n), [], np.zeros(n)
    for i in range(n):
        P = P0
        while P > 1:
            c, ys = _exact_cdf(P); y = np.interp(rng.random(), c, ys)
            Eg.append(y * P); P *= 1 - y; ng[i] += 1
        Pf[i] = P
    return Pf, np.array(Eg), ng


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--out", default="results_vc"); ap.add_argument("--n", type=int, default=4000)
    a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
    rows = []
    for P in np.concatenate([1 + np.geomspace(1e-9, 1e-2, 15), np.geomspace(1.02, 400, 50)]):
        G, Gy = rates(P)
        rows.append(dict(P=P, logE_eV_at_lP=np.log10(P * PTH_LP), Gamma_eV=G, mfp_m=HBARC / G, loss_length_m=HBARC / Gy))
    pd.DataFrame(rows).to_csv(os.path.join(a.out, "vc_rates.csv"), index=False)
    Pg = np.concatenate([1 + np.geomspace(1e-6, 0.1, 25), np.geomspace(1.1, 40, 60)]); yg = np.linspace(1e-4, 1 - 1e-6, 4001)
    cdfs = tables(Pg, yg); np.savez(os.path.join(a.out, "vc_tables.npz"), P=Pg, y=yg, cdf=cdfs, ystar=YSTAR)
    rng = np.random.default_rng(7); out = []
    for P0 in [1.001, 1.01, 1.1, 1.5, 2, 3, 4.3]:
        Pf, Eg, ng = cascade(P0, Pg, yg, cdfs, rng, a.n)
        Pys = P0
        while Pys > 1:
            Pys *= 1 - YSTAR
        out.append(dict(P0=P0, Pf_ystar=Pys, Pf_mean=Pf.mean(), Pf_p16=np.quantile(Pf, .16), Pf_p84=np.quantile(Pf, .84),
                        n_emit=ng.mean(), Egamma_mean_over_P0=Eg.mean() / P0, frac_to_photons=1 - Pf.mean() / P0))
    pd.DataFrame(out).to_csv(os.path.join(a.out, "vc_cascade.csv"), index=False)
    print(f"y* = {YSTAR:.4f}, log10 E_th(l_P) = {np.log10(PTH_LP):.4f}")


if __name__ == "__main__":
    main()
