"""Cascade cooling tables with competing N -> N gamma and N -> N pi emission (10 Dec 2026).

Extends vc_cool.py: the u = log10(E / E_th(gamma)) grid runs to UMAX = 1.5 (E/E_th <= 31.6) instead of stopping at the
pion threshold. At each grid energy a nucleon emits a photon or a pion with probabilities Gamma_gamma : Gamma_pi
(15_vc_rate.py, vc_pion_pair.py); the momentum fraction is drawn from the corresponding dGamma/dy. Pions: share 1/3
pi0 -> 2 gamma (lab energy split flat, 4-point Gauss-Legendre as liv_physics.cool_nucleon), 2/3 charged -> lost.
Pair emission N -> N e+e- is not included: Gamma_ee / Gamma_gamma <= 9e-5 (vc_pion_pair.dGdy_ee).
Above UMAX (outside the fits that shape the profile) the nucleon is brought below UMAX by fixed-fraction pion steps as
in liv_physics.cool_nucleon (the earlier treatment).
Configuration (module variables, set before build): KERNEL in {nominal, pointlike, dipole4} applies to both channels
(photon: G_D^2 / 1 / G_D^4; pion: axial dipole F^2 / 1 / F^4); PION in {on, off}.
Exposes UG, FB, PB, DU, LTH, VR, build(mode), landing(lg, flags) with the vc_cool interface used by
17_export_from_matrices.py.
"""
import numpy as np
import liv_physics as L
import vc_cool as VC
import vc_pion_pair as PP

VR = VC.VR
LTH, DU, DF, UF0 = VC.LTH, VC.DU, VC.DF, VC.UF0
UMAX = 1.5
UG = np.round(np.arange(0.0, UMAX + DU / 2, DU), 6)
UG1 = UMAX + 0.01
FB = np.arange(UF0, 0.0 + 1e-9, DF)
PB = np.arange(UF0, UG1 + 1e-9, DF)
P_PI = PP.threshold_pi()[0]
KERNEL, PION, M_DEFAULT = "nominal", "on", 500
GD2_NOM = VR.GD2


def _set_kernel():
    VR.GD2 = {"nominal": GD2_NOM, "pointlike": (lambda t: 1.0 + 0.0 * np.asarray(t, float)),
              "dipole4": (lambda t: GD2_NOM(t) ** 2)}[KERNEL]
    PP.VR.GD2 = VR.GD2


def _quant(y, f, M):
    c = np.concatenate([[0], np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(y))])
    G = c[-1]; c /= G
    return np.interp((np.arange(M) + 0.5) / M, c, y), G


def channels(P, M):
    """[(name, Gamma [eV], y quantiles)] for the open channels at P."""
    out = []
    w = VR.window(P)
    if w is not None:
        y = np.linspace(w[0], w[1], 20001)[1:-1]; q, G = _quant(y, VC.dGdy_vec(y, P), M); out.append(("gamma", G, q))
    if PION == "on" and P > P_PI:
        w = PP.window_pi(P, n=200001)
        if w is not None:
            y = np.linspace(w[0], w[1], 20001)[1:-1]; q, G = _quant(y, PP.dGdy_pi(y, P, KERNEL), M); out.append(("pion", G, q))
    return out


def build(mode="rate", M=None):
    """T[i]: final log P distribution (FB bins) for injection at UG[i]; S[i]: expected photon number per PB bin;
    Ef, Eg, El: mean final nucleon energy, photon energy, lost energy (charged pions), units of E_th(gamma);
    B[i]: pion branching at UG[i]."""
    M = M or M_DEFAULT; _set_kernel()
    nU, nF, nP = len(UG), len(FB) - 1, len(PB) - 1
    T = np.zeros((nU, nF)); S = np.zeros((nU, nP)); Ef = np.zeros(nU); Eg = np.zeros(nU); El = np.zeros(nU); B = np.zeros(nU)
    fb = lambda lp: np.clip(np.floor((lp - UF0) / DF).astype(int), 0, nF - 1)
    pb = lambda lp: np.clip(np.floor((lp - UF0) / DF).astype(int), 0, nP - 1)
    ys = VR.YSTAR; T[0, fb(np.array([np.log10(1 - ys)]))[0]] = 1.0; Ef[0] = 1 - ys; Eg[0] = ys
    S[0, pb(np.array([np.log10(ys)]))[0]] = 1.0
    gu, gw = L._GL_U, L._GL_W
    for i in range(1, nU):
        P = 10 ** UG[i]; ch = channels(P, M); Gt = sum(c[1] for c in ch)
        for name, G, y in ch:
            w = G / Gt / M
            if name == "pion":
                B[i] = G / Gt; Epi = y * P
                for u, ww in zip(gu, gw):                     # pi0 share 1/3, two photons per pi0
                    np.add.at(S[i], pb(np.log10(u * Epi)), w * ww / 3); np.add.at(S[i], pb(np.log10((1 - u) * Epi)), w * ww / 3)
                Eg[i] += w * np.sum(Epi) / 3; El[i] += w * np.sum(Epi) * 2 / 3
            else:
                np.add.at(S[i], pb(np.log10(y * P)), w); Eg[i] += w * np.sum(y * P)
            lp2 = np.log10(P * (1 - y)); done = lp2 <= 0
            np.add.at(T[i], fb(lp2[done]), w); Ef[i] += w * np.sum(10 ** lp2[done])
            if (~done).any():
                x = lp2[~done] / DU; j = np.floor(x).astype(int); t = x - j
                cw = np.bincount(j, weights=w * (1 - t), minlength=i + 1) + np.bincount(j + 1, weights=w * t, minlength=i + 1)
                cw = cw[:i + 1]; assert cw[i] == 0.0, (i, P, name)
                T[i] += cw @ T[:i + 1]; S[i] += cw @ S[:i + 1]
                Ef[i] += cw @ Ef[:i + 1]; Eg[i] += cw @ Eg[:i + 1]; El[i] += cw @ El[:i + 1]
    return dict(T=T, S=S, Ef=Ef, Eg=Eg, El=El, B=B, mode=f"full/{KERNEL}/pion={PION}", M=M)


def landing(lg_lp, flags=None):
    """Above UMAX: fixed-fraction pion steps (liv_physics) until log P <= UMAX. Returns (photons, lost, u)."""
    f = dict(L.DEFAULT_FLAGS, **(flags or {}))
    E = 10 ** lg_lp; Emax = 10 ** (LTH + UMAX); ph = []; lost = 0.0
    while E > Emax:
        Epi = L.Y_THR["pion"] * E; E -= Epi; w0 = f["pi0_share"]
        for u, w in zip(L._GL_U, L._GL_W):
            ph.append((np.log10(u * Epi), w0 * w)); ph.append((np.log10((1 - u) * Epi), w0 * w))
        lost += (1 - w0) * Epi
    return ph, lost, np.log10(E) - LTH
