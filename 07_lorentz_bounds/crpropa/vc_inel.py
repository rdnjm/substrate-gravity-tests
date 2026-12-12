#!/usr/bin/env python3
"""Inelastic vacuum-Cherenkov photon emission N -> X gamma for the lattice dispersion (review item 5, 11 Dec 2026).

Rate (derivation in the review-2 notes; elastic limit reproduces vc_cool.dGdy_vec with SACHS set):

    dGamma / dy dW^2 = alpha / (2 p) * [ 2 F1(W^2, Q^2) + k_T^2 F2(W^2, Q^2) / (y^2 M nu) ]

    k_T^2 = y (1 - y) M^2 (X D(y) + 1) - y W^2      (energy conservation, S_X = S_N for the hadronic state)
    Q^2   = M^2 X S_gamma y^4                       (photon off-shellness, as for the elastic form factors)
    2 M nu = W^2 - M^2 + Q^2,   X = F0 P^4

Structure functions F1, F2 per free nucleon:
  * W < 3 GeV:  Christy & Bosted fit (proton: PRC 81 (2010) 055213, arXiv:0712.3731; neutron: Bosted & Christy,
    PRC 77 (2008) 065206, arXiv:0711.0159), tabulated from F1F209.f (JLab simc_gfortran) by inel/tab.f (data/christy_bosted_F1F2.txt.gz);
    for Q^2 > 10 GeV^2 the Q^2 = 10 value is scaled with the ALLM97 Q^2 dependence.
  * W > 3 GeV:  ALLM97 F2 (Abramowicz & Levy, hep-ph/9712415, Table 2), R = sigma_L / sigma_T = RDIS,
    F2n = F2p * max(0.25, 1 - 0.8 x).  Linear blend between W = 2.5 and 3.0 GeV.
"""
import os
import numpy as np
from scipy.interpolate import RegularGridInterpolator

import vc_cool as VC

VR = VC.VR
MG = 0.938272                      # GeV, for the structure-function variables
MPI = 0.13957
WTH = MG + MPI + 1e-4
RDIS = 0.18
W_BLEND = (2.5, 3.0)
QCB_MAX = 10.0
ALLM = {'m02': 0.31985, 'mP2': 49.457, 'mR2': 0.15052, 'Q02': 0.52544, 'L2': 0.06527,
        'cP': (0.28067, 0.22291, 2.1979), 'aP': (-0.0808, -0.44812, 1.1709), 'bP': (0.36292, 1.8917, 1.8439),
        'cR': (0.80107, 0.97307, 3.4942), 'aR': (0.58400, 0.37888, 2.6063), 'bR': (0.01147, 3.7582, 0.49338)}
_HERE = os.path.dirname(os.path.abspath(__file__))
TABLE = os.path.join(_HERE, "data", "christy_bosted_F1F2.txt.gz")


def allm_F2(W2, Q2):
    W2 = np.asarray(W2, float); Q2 = np.asarray(Q2, float); A = ALLM
    t = np.log(np.log((Q2 + A['Q02']) / A['L2']) / np.log(A['Q02'] / A['L2']))
    f = lambda p: p[0] + p[1] * t ** p[2]
    g = lambda p: p[0] + (p[0] - p[1]) * (1 / (1 + t ** p[2]) - 1)
    cP, aP, bP = g(A['cP']), g(A['aP']), f(A['bP']); cR, aR, bR = f(A['cR']), f(A['aR']), f(A['bR'])
    xP = 1 / (1 + (W2 - MG ** 2) / (Q2 + A['mP2'])); xR = 1 / (1 + (W2 - MG ** 2) / (Q2 + A['mR2']))
    x = Q2 / (Q2 + W2 - MG ** 2)
    return Q2 / (Q2 + A['m02']) * (cP * xP ** aP * (1 - x) ** bP + cR * xR ** aR * (1 - x) ** bR)


def _f1_from_f2(F2, W2, Q2, R):
    x = Q2 / (Q2 + W2 - MG ** 2)
    return F2 * (1 + 4 * MG ** 2 * x ** 2 / Q2) / (2 * x * (1 + R))


_CB = {}


def _load_cb():
    if _CB:
        return _CB
    d = np.loadtxt(TABLE)
    nq = len(np.unique(d[:, 0])); nw = len(d) // nq
    lq = np.log10(d[:, 0]).reshape(nq, nw)[:, 0]
    W = d[:, 1].reshape(nq, nw)[0]
    s = np.sqrt((W - W[0]) / (W[-1] - W[0]))
    for k, name in [(2, "F1p"), (3, "F2p"), (4, "F1n"), (5, "F2n")]:
        _CB[name] = RegularGridInterpolator((lq, s), np.clip(d[:, k].reshape(nq, nw), 0.0, None), bounds_error=False, fill_value=None)
    _CB["W0"], _CB["W1"], _CB["lq"] = W[0], W[-1], (lq[0], lq[-1])
    return _CB


def _cb(nuc, W, Q2):
    T = _load_cb()
    s = np.sqrt(np.clip((W - T["W0"]) / (T["W1"] - T["W0"]), 0.0, 1.0))
    lq = np.clip(np.log10(Q2), T["lq"][0], T["lq"][1])
    pts = np.stack([lq, s], -1)
    return T["F1" + nuc](pts), T["F2" + nuc](pts)


def F12(nuc, W2, Q2):
    """F1, F2 of a free proton (nuc='p') or neutron ('n') at W^2, Q^2 in GeV^2 (arrays, broadcast)."""
    W2, Q2 = np.broadcast_arrays(np.asarray(W2, float), np.asarray(Q2, float))
    W = np.sqrt(W2)
    # DIS part
    F2d = allm_F2(W2, Q2)
    if nuc == "n":
        x = Q2 / (Q2 + W2 - MG ** 2); F2d = F2d * np.maximum(0.25, 1 - 0.8 * x)
    F1d = _f1_from_f2(F2d, W2, Q2, RDIS)
    # resonance part, Q2 > 10 scaled with ALLM97
    qc = np.minimum(Q2, QCB_MAX)
    F1c, F2c = _cb(nuc, W, qc)
    sc = np.where(Q2 > QCB_MAX, allm_F2(W2, Q2) / np.maximum(allm_F2(W2, qc), 1e-300), 1.0)
    F1c, F2c = F1c * sc, F2c * sc
    b = np.clip((W - W_BLEND[0]) / (W_BLEND[1] - W_BLEND[0]), 0.0, 1.0)
    F1 = (1 - b) * F1c + b * F1d; F2 = (1 - b) * F2c + b * F2d
    below = W < WTH
    return np.where(below, 0.0, F1), np.where(below, 0.0, F2)


def w2max(y, P):
    """Largest W^2 [eV^2] allowed at photon fraction y."""
    X = VR.F0 * P ** 4
    return (1 - y) * VR.MP ** 2 * (X * VR.D(y) + 1)


def window(P, n=200001):
    """y range where W_max(y) > M + m_pi, or None."""
    y = np.linspace(1e-6, 1 - 1e-9, n); ok = w2max(y, P) > (WTH * 1e9) ** 2
    if not ok.any():
        return None
    return y[ok].min(), y[ok].max()


def density(y, s, P, nuc):
    """dGamma/dy ds [eV] on the map W^2 = W2min + s (W2max(y) - W2min); y, s broadcastable arrays."""
    M2 = VR.MP ** 2; X = VR.F0 * P ** 4; p = P * VR.PTH_LP
    W2min = (WTH * 1e9) ** 2; W2top = w2max(y, P); span = np.maximum(W2top - W2min, 0.0)
    W2 = W2min + s * span
    kt2 = np.maximum(y * (1 - y) * M2 * (X * VR.D(y) + 1) - y * W2, 0.0)
    Q2 = M2 * X * VR.SG * y ** 4
    W2g, Q2g = W2 / 1e18, Q2 / 1e18
    F1, F2 = F12(nuc, W2g, Q2g)
    Mnu = 0.5 * (W2 - M2 + Q2)
    br = 2 * F1 + kt2 * F2 / (y ** 2 * Mnu)
    return np.where(span > 0, VR.ALPHA / (2 * p) * br * span, 0.0)
