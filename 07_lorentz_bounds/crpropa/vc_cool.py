"""Cooling tables for the mixed-fit export (7 Dec 2026): 'rate' (cascade with photon fractions drawn from
dGamma/dy of 15_vc_rate.py), 'threshold' (nucleon keeps E_th; extreme), 'ystar_dp' (spike at y*; must reproduce the
fixed-fraction table of analysis.CoolTable, test only). Pion emission above its threshold: fixed fraction, as in
liv_physics.cool_nucleon. Energies in units of the N -> N gamma threshold, P = E / E_th."""
import importlib.util, os
import numpy as np
import liv_physics as L

_s = importlib.util.spec_from_file_location("vcrate", os.path.join(os.path.dirname(os.path.abspath(__file__)), "15_vc_rate.py"))
VR = importlib.util.module_from_spec(_s); _s.loader.exec_module(VR)
LTH = L.LOG_ETH_LP["gamma"]                         # log10 E_th(gamma) at a = l_P
UPI = L.LOG_ETH_LP["pion"] - LTH                    # log10 of pion threshold in units of E_th(gamma)
DU, DF, UF0, UG1 = 0.001, 0.001, -4.0, UPI + 0.01   # u grid step, final/photon bin width, lowest final log P, top photon bin
UG = np.round(np.arange(0.0, UPI + DU, DU), 6)      # injection u = log10 P grid (UG[0] = 0 is threshold)
FB = np.arange(UF0, 0.0 + 1e-9, DF)                 # final-energy bin edges (log P)
PB = np.arange(UF0, UG1 + 1e-9, DF)                 # photon bin edges (log Egamma/E_th)


# Elastic Sachs form factors, BBBA05 (Bradford, Bodek, Budd & Arrington, hep-ex/0602017, Table 1):
# G(Q^2) = sum_k a_k tau^k / (1 + sum_k b_k tau^k), tau = Q^2 / 4M^2; magnetic ones normalised to mu.
BBBA05 = {"GEp": ([1.0, -0.0578], [11.1, 13.6, 33.0]), "GMp": ([1.0, 0.150], [11.1, 19.6, 7.54]),
          "GEn": ([0.0, 1.25, 1.30], [-9.86, 305.0, -758.0, 802.0]), "GMn": ([1.0, 1.81], [14.1, 20.7, 68.7])}
MU = {"p": 2.7928473, "n": -1.9130427}
SACHS = None          # None: Dirac point-like x G_D^2 (nominal); "p" or "n": elastic Sachs form factors (Budnev weights)


def _bbba(name, t):
    a, b = BBBA05[name]; tau = t / (4 * VR.MP ** 2)
    return sum(ak * tau ** k for k, ak in enumerate(a)) / (1 + sum(bk * tau ** (k + 1) for k, bk in enumerate(b)))


def sachs_DC(t, nuc):
    """Equivalent-photon weights for an elastic nucleon (Budnev et al., Phys. Rep. 15 (1975) 181):
    D = (4M^2 G_E^2 + Q^2 G_M^2) / (4M^2 + Q^2), C = G_M^2, with Q^2 = |t|."""
    GE = _bbba("GE" + nuc, t); GM = MU[nuc] * _bbba("GM" + nuc, t); m2 = VR.MP ** 2
    return (4 * m2 * GE ** 2 + t * GM ** 2) / (4 * m2 + t), GM ** 2


def dGdy_vec(y, P):
    X = VR.F0 * P ** 4; Q = VR.MP ** 2 * (X * VR.D(y) - y / (1 - y)); t = VR.MP ** 2 * X * VR.SG * y ** 4
    kt2 = y * (1 - y) * Q
    if SACHS is None:
        num = ((1 + (1 - y) ** 2) * kt2 + y ** 4 * VR.MP ** 2) * VR.GD2(t)
    else:
        Dw, Cw = sachs_DC(t, SACHS)
        num = 2 * (1 - y) * kt2 * Dw + y ** 2 * (kt2 + y ** 2 * VR.MP ** 2) * Cw
    out = VR.ALPHA * num / (2 * P * VR.PTH_LP * y ** 2 * (1 - y))
    return np.where(Q > 0, out, 0.0)


def quantiles(P, M, mode):
    if mode == "ystar_dp":
        return np.full(M, VR.YSTAR)
    w = VR.window(P)
    y = np.linspace(w[0], w[1], 20001)[1:-1]
    f = dGdy_vec(y, P); c = np.concatenate([[0], np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(y))]); c /= c[-1]
    return np.interp((np.arange(M) + 0.5) / M, c, y[:len(c)] if len(c) == len(y) else np.concatenate([y[:1], y[1:]]))


def build(mode="rate", M=500):
    """T[i]: distribution of final log P over FB bins for injection at UG[i] (i >= 1); S[i]: expected photon number per PB bin;
    Ef[i], Eg[i]: exact mean final energy and mean total photon energy (units of E_th)."""
    nU, nF, nP = len(UG), len(FB) - 1, len(PB) - 1
    T = np.zeros((nU, nF)); S = np.zeros((nU, nP)); Ef = np.zeros(nU); Eg = np.zeros(nU)
    fb = lambda lp: np.clip(np.floor((lp - UF0) / DF).astype(int), 0, nF - 1)
    pb = lambda lp: np.clip(np.floor((lp - UF0) / DF).astype(int), 0, nP - 1)
    # u = 0 entry = limit P -> 1+ (one emission at y*; 'threshold' mode: no emission), so that interpolation just above
    # threshold is consistent. Nucleons that end with P <= 1 are binned directly and never use this entry.
    if mode == "threshold":
        T[0, -1] = 1.0; Ef[0] = 1.0
    else:
        ys = VR.YSTAR; T[0, fb(np.array([np.log10(1 - ys)]))[0]] = 1.0; Ef[0] = 1 - ys; Eg[0] = ys
        S[0, pb(np.array([np.log10(ys)]))[0]] = 1.0
    fb = lambda lp: np.clip(np.floor((lp - UF0) / DF).astype(int), 0, nF - 1)
    pb = lambda lp: np.clip(np.floor((lp - UF0) / DF).astype(int), 0, nP - 1)
    for i in range(1, nU):
        P = 10 ** UG[i]
        if mode == "threshold":
            T[i, -1] = 1.0; Ef[i] = 1.0; Eg[i] = P - 1.0
            np.add.at(S[i], pb(np.array([np.log10(P - 1.0)])), 1.0); continue
        y = quantiles(P, M, mode); w = 1.0 / M
        lp2 = np.log10(P * (1 - y)); np.add.at(S[i], pb(np.log10(y * P)), w); Eg[i] += w * np.sum(y * P)
        done = lp2 <= 0
        np.add.at(T[i], fb(lp2[done]), w); Ef[i] += w * np.sum(10 ** lp2[done])
        if (~done).any():
            x = lp2[~done] / DU; j = np.floor(x).astype(int); t = x - j
            for jj, tt in zip(j, t):
                T[i] += w * ((1 - tt) * T[jj] + tt * T[jj + 1]); S[i] += w * ((1 - tt) * S[jj] + tt * S[jj + 1])
                Ef[i] += w * ((1 - tt) * Ef[jj] + tt * Ef[jj + 1]); Eg[i] += w * ((1 - tt) * Eg[jj] + tt * Eg[jj + 1])
    return dict(T=T, S=S, Ef=Ef, Eg=Eg, mode=mode, M=M)


def landing(lg_lp, flags=None):
    """For nucleon log10 E (a = l_P frame): pion-chain photons (list of (log10 E, weight)), lost energy, and the log P at which
    the nucleon enters the gamma-cascade table (<= UPI), following liv_physics.cool_nucleon for the pion part."""
    f = dict(L.DEFAULT_FLAGS, **(flags or {}))
    E = 10 ** lg_lp; thp = 10 ** L.LOG_ETH_LP["pion"]; ph = []; lost = 0.0
    while f["pion"] and E > thp:
        Epi = L.Y_THR["pion"] * E; E -= Epi; w0 = f["pi0_share"]
        for u, w in zip(L._GL_U, L._GL_W):
            ph.append((np.log10(u * Epi), w0 * w)); ph.append((np.log10((1 - u) * Epi), w0 * w))
        lost += (1 - w0) * Epi
    return ph, lost, np.log10(E) - LTH
