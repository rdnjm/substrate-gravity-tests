"""First-order responses dGamma_A of the long-range Majorana ring to Hamiltonian perturbations
(Daleckii-Krein, restricted to the sign-changing blocks; same algebra as first_law_response.Ring.dGamma, ~4x cheaper).

dGamma = s0 Re(i V [F o (V^dag i dA V)] V^dag),  F_mn = (sgn w_m - sgn w_n)/(w_m - w_n)  is non-zero only for opposite signs, so
dM = V_- Y V_+^dag + h.c.,   Y = F_-+ o (V_-^dag i dA V_+),  F_-+ = -2/(w_- - w_+).
Probes:
  bump(x0, sig): every term scaled by 1 + eps g(midpoint), g Gaussian (repo rule 'mid', decomposition_bumps.py).
  term(idx):     a single Hamiltonian term scaled by 1 + eps (single-term probe; responses not spanned by smooth bumps).
"""
import numpy as np
import scipy.sparse as spr


class Responder:
    def __init__(self, ring, rows):
        self.ring = ring; self.rows = np.asarray(rows)
        w = ring.w; V = ring.V
        neg = w < 0; pos = w > 0
        assert neg.sum() == pos.sum() == ring.N
        self.Vn = np.ascontiguousarray(V[:, neg]); self.Vp = np.ascontiguousarray(V[:, pos])
        self.VnH = np.ascontiguousarray(self.Vn.conj().T)
        self.Fnp = -2.0 / (w[neg][:, None] - w[pos][None, :])
        self.VAn = self.Vn[self.rows]; self.VAp = self.Vp[self.rows]

    def dA(self, dc):
        r = self.ring; N2 = 2 * r.N
        keep = np.abs(dc) > 0
        M = spr.coo_matrix((2 * dc[keep] * r.bc[keep], (r.j[keep], r.k[keep])), shape=(N2, N2)).tocsr()
        return M - M.T

    def dGA(self, dc):
        Xr = self.dA(dc) @ self.Vp                      # (2N, N)
        X = 1j * (self.VnH @ Xr)                          # V_-^dag (i dA) V_+
        Y = self.Fnp * X
        Z = self.VAn @ Y @ self.VAp.conj().T
        return self.ring.s0 * np.real(1j * (Z + Z.conj().T))

    def bump(self, x0, sig, cut=1e-14):
        dc = self.ring.bump_scale(x0, sig, "mid")
        dc = np.where(np.abs(dc) > cut * np.abs(dc).max(), dc, 0.0)
        return self.dGA(dc)

    def term(self, idx):
        dc = np.zeros(len(self.ring.c)); dc[idx] = self.ring.c[idx]
        return self.dGA(dc)
