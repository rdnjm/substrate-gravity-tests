#!/usr/bin/env python3
"""Cascade cooling tables with three competing channels (11 Dec 2026, review item 5):

  gamma : elastic N -> N gamma with Sachs form factors of the nucleon NUC (vc_cool.SACHS = NUC; BBBA05)
  pion  : N -> N pi (vc_pion_pair, nominal dipole kernel), as in vc_cool2
  inel  : N -> X gamma, X -> N + pions (vc_inel; Christy-Bosted below W = 3 GeV, ALLM97 above)

Hadronic final state X (mass W, light-cone fraction 1 - y of the parent), leading-nucleon fraction z of X:
  W < 2 GeV  : two-body N pi decay, isotropic in the X rest frame -> z uniform in [(E*-p*)/W, (E*+p*)/W]
  W >= 2 GeV : z uniform in [0, (E*+p*)/W]  (flat leading-baryon x_F spectrum)
  pions carry (1 - z); one effective pion (HADRON_NPI = 1, hardest photons); pi0 share 2/3 for W < 1.4 GeV
  (Delta isospin), 1/3 above; pi0 -> 2 gamma with a uniform energy split; charged-pion energy is counted as lost.
Same table layout as vc_cool2.build (T, S, Ef, Eg, El, B) plus B_inel.
Module settings: NUC in {"p", "n"}, INEL in {"on", "off"}, PION in {"on", "off"}, M_DEFAULT,
ZMODEL in {"nominal", "hard", "soft", "min"}, INEL_SCALE (multiplies Gamma_inel), PI0, NPI.
"""
import numpy as np
from scipy.stats import qmc

import liv_physics as L
import vc_cool as VC
import vc_cool2 as V2
import vc_pion_pair as PP
import vc_inel as VI

VR = VC.VR
LTH, DU, DF, UF0 = VC.LTH, VC.DU, VC.DF, VC.UF0
UMAX, UG, UG1, FB, PB, P_PI = V2.UMAX, V2.UG, V2.UG1, V2.FB, V2.PB, V2.P_PI
NUC, INEL, PION, M_DEFAULT = "p", "on", "on", 500
ZMODEL, INEL_SCALE = "nominal", 1.0     # brackets: ZMODEL "hard" (z = z_max), "soft" (z uniform in [0, z_max] at all W),
                                        # "min" (z = two-body minimum below W = 2 GeV, z = 0 above: maximum energy to pions)
PI0 = None        # review 3 (13 Dec 2026): if set, pi0 share of the pion energy in both the inel and the pion channel
NPI = 1           # review 3: pion energy of the inelastic final state split equally among NPI pions (1 = hardest photons)
NY, NV = 400, 200
MN, MPI = 0.938272, 0.13957
landing = V2.landing


def _quant(y, f, M):
    return V2._quant(y, f, M)


def _two_body(W):
    Es = (W ** 2 + MN ** 2 - MPI ** 2) / (2 * W); ps = np.sqrt(np.maximum(Es ** 2 - MN ** 2, 0.0))
    return (Es - ps) / W, (Es + ps) / W


def inel_samples(P, M, nuc):
    """Gamma_inel [eV] and M stratified samples (y, W [GeV], z) from dGamma/dy dW^2, or None."""
    w = VI.window(P, n=20001)
    if w is None:
        return None
    y = np.linspace(w[0], w[1], NY + 2)[1:-1]; v = (np.arange(NV) + 0.5) / NV; s = v ** 2
    Y, S = np.meshgrid(y, s, indexing="ij")
    dens = VI.density(Y, S, P, nuc) * (2 * v / NV)[None, :]          # per y, per v-cell
    gy = dens.sum(1); G = np.trapezoid(gy, y)
    if not G > 0:
        return None
    u = qmc.Sobol(3, scramble=True, seed=20261211).random(M)
    cy = np.concatenate([[0], np.cumsum(0.5 * (gy[1:] + gy[:-1]) * np.diff(y))]); cy /= cy[-1]
    ys = np.interp(u[:, 0], cy, y)
    j = np.clip(np.searchsorted(y, ys) - 1, 0, NY - 2)
    cv = np.cumsum(dens, 1); cv = cv / np.maximum(cv[:, -1:], 1e-300)
    vs = np.array([np.interp(uu, np.concatenate([[0], cv[jj]]), np.concatenate([[0], v + 0.5 / NV])) for uu, jj in zip(u[:, 1], j)])
    W2min = (VI.WTH * 1e9) ** 2; W2 = W2min + vs ** 2 * np.maximum(VI.w2max(ys, P) - W2min, 0.0)
    W = np.sqrt(W2) / 1e9
    zlo, zhi = _two_body(W)
    if ZMODEL == "hard":
        z = zhi
    elif ZMODEL == "min":
        z = np.where(W < 2.0, zlo, 0.0)
    else:
        zlo = np.where((W < 2.0) & (ZMODEL == "nominal"), zlo, 0.0)
        z = zlo + u[:, 2] * (zhi - zlo)
    return G * INEL_SCALE, ys, W, z


def channels(P, M):
    out = []
    VC.SACHS = NUC
    try:
        w = VR.window(P)
        if w is not None:
            y = np.linspace(w[0], w[1], 20001)[1:-1]; q, G = _quant(y, VC.dGdy_vec(y, P), M); out.append(("gamma", G, q))
    finally:
        VC.SACHS = None
    if PION == "on" and P > P_PI:
        w = PP.window_pi(P, n=200001)
        if w is not None:
            y = np.linspace(w[0], w[1], 20001)[1:-1]; q, G = _quant(y, PP.dGdy_pi(y, P, "nominal"), M); out.append(("pion", G, q))
    if INEL == "on":
        r = inel_samples(P, M, NUC)
        if r is not None:
            out.append(("inel", r[0], r[1:]))
    return out


def build(mode="rate", M=None):
    M = M or M_DEFAULT; V2.KERNEL = "nominal"; V2._set_kernel()
    nU, nF, nP = len(UG), len(FB) - 1, len(PB) - 1
    T = np.zeros((nU, nF)); S = np.zeros((nU, nP)); Ef = np.zeros(nU); Eg = np.zeros(nU); El = np.zeros(nU)
    B = np.zeros(nU); BI = np.zeros(nU)
    fb = lambda lp: np.clip(np.floor((lp - UF0) / DF).astype(int), 0, nF - 1)
    pb = lambda lp: np.clip(np.floor((lp - UF0) / DF).astype(int), 0, nP - 1)
    ys = VR.YSTAR; T[0, fb(np.array([np.log10(1 - ys)]))[0]] = 1.0; Ef[0] = 1 - ys; Eg[0] = ys
    S[0, pb(np.array([np.log10(ys)]))[0]] = 1.0
    gu, gw = L._GL_U, L._GL_W
    fpi = 1 / 3 if PI0 is None else float(PI0)
    for i in range(1, nU):
        P = 10 ** UG[i]; ch = channels(P, M); Gt = sum(c[1] for c in ch)
        for name, G, smp in ch:
            w = G / Gt / M
            if name == "pion":
                y = smp; B[i] = G / Gt; Epi = y * P
                for u, ww in zip(gu, gw):
                    np.add.at(S[i], pb(np.log10(u * Epi)), w * ww * fpi); np.add.at(S[i], pb(np.log10((1 - u) * Epi)), w * ww * fpi)
                Eg[i] += w * np.sum(Epi) * fpi; El[i] += w * np.sum(Epi) * (1 - fpi)
                lp2 = np.log10(P * (1 - y))
            elif name == "inel":
                y, W, z = smp; BI[i] = G / Gt
                np.add.at(S[i], pb(np.log10(y * P)), w); Eg[i] += w * np.sum(y * P)
                Epi = (1 - y) * (1 - z) * P; f0 = np.where(W < 1.4, 2 / 3, 1 / 3) if PI0 is None else np.full(W.shape, float(PI0)); ok = Epi > 0
                for u, ww in zip(gu, gw):
                    np.add.at(S[i], pb(np.log10(u * Epi[ok] / NPI)), w * ww * f0[ok] * NPI); np.add.at(S[i], pb(np.log10((1 - u) * Epi[ok] / NPI)), w * ww * f0[ok] * NPI)
                Eg[i] += w * np.sum(Epi * f0); El[i] += w * np.sum(Epi * (1 - f0))
                lp2 = np.log10(np.maximum(P * (1 - y) * z, 1e-300))
            else:
                y = smp
                np.add.at(S[i], pb(np.log10(y * P)), w); Eg[i] += w * np.sum(y * P)
                lp2 = np.log10(P * (1 - y))
            done = lp2 <= 0
            np.add.at(T[i], fb(lp2[done]), w); Ef[i] += w * np.sum(10 ** lp2[done])
            if (~done).any():
                x = lp2[~done] / DU; j = np.floor(x).astype(int); t = x - j
                cw = np.bincount(j, weights=w * (1 - t), minlength=i + 1) + np.bincount(j + 1, weights=w * t, minlength=i + 1)
                cw = cw[:i + 1]; assert cw[i] == 0.0, (i, P, name)
                T[i] += cw @ T[:i + 1]; S[i] += cw @ S[:i + 1]
                Ef[i] += cw @ Ef[:i + 1]; Eg[i] += cw @ Eg[:i + 1]; El[i] += cw @ El[:i + 1]
    return dict(T=T, S=S, Ef=Ef, Eg=Eg, El=El, B=B, BI=BI, mode=f"full3/{NUC}/inel={INEL}/pion={PION}/z={ZMODEL}/scale={INEL_SCALE:g}" + ("" if PI0 is None else f"/pi0={PI0:g}") + ("" if NPI == 1 else f"/npi={NPI}"), M=M)
