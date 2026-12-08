"""
Exact first-order (linear-response) first-law quantities for the long-range Majorana ring of free_fermion_first_law.py.

One diagonalisation of i A0 = V diag(w) V^dag gives Gamma0 = s0 Re(i V sign(w) V^dag). For a perturbation A0 + eps dA,
    dGamma = s0 Re(i V [F o (V^dag (i dA) V)] V^dag),   F_mn = (sign w_m - sign w_n) / (w_m - w_n)   (Daleckii–Krein),
and the entropy derivative of a region A is S' = -(1/2) tr[arctanh(i Gamma_A) (i dGamma_A)].
Bump rules (how term t is scaled, 1 + eps s_t): 'mid', 'end', 'smear', 'crit'  (see prereg_bookkeeping_decomposition.md).
Placement rules for K'_geo: 'mid', 'split', 'smear'.
"""
import numpy as np
from scipy.special import erf
import free_fermion_first_law as ffl


class Ring:
    def __init__(self, N, lam=0.0, alpha=np.inf):
        self.N = N
        J, h, v = ffl.couplings(N, lam=lam, alpha=alpha)
        self.J, self.h, self.v = J, h, v
        rs = np.arange(1, len(J)); rs = rs[J[1:] != 0]
        i = np.arange(N)
        # site terms
        jj = [2 * i]; kk = [2 * i + 1]; cc = [np.full(N, h)]; si = [i]; sj = [i]; rr = [np.zeros(N, int)]
        for r in rs:
            jj.append(2 * i + 1); kk.append((2 * (i + r)) % (2 * N)); cc.append(np.full(N, J[r]))
            si.append(i); sj.append((i + r) % N); rr.append(np.full(N, r))
        self.j = np.concatenate(jj); self.k = np.concatenate(kk); self.c = np.concatenate(cc)
        self.si = np.concatenate(si); self.sj = np.concatenate(sj); self.r = np.concatenate(rr)
        self.wrap = (self.si + self.r) >= N
        self.bc = np.where(self.wrap, -1.0, 1.0)
        self.x0 = self.si + self.r / 2.0                       # unwrapped midpoint
        A0 = self._assemble(self.c)
        w, V = np.linalg.eigh(1j * A0)
        G = np.real(1j * (V * np.sign(w)) @ V.conj().T)
        self.s0 = 1.0 if 0.25 * np.sum(A0 * G) <= -0.25 * np.sum(A0 * G) else -1.0
        self.G = self.s0 * G; self.w = w; self.V = V
        sg = np.sign(w); dw = w[:, None] - w[None, :]
        with np.errstate(divide="ignore", invalid="ignore"):
            F = (sg[:, None] - sg[None, :]) / dw
        F[sg[:, None] == sg[None, :]] = 0.0
        self.F = F

    def _assemble(self, coef):
        A = np.zeros((2 * self.N, 2 * self.N))
        np.add.at(A, (self.j, self.k), 2 * coef * self.bc)
        np.add.at(A, (self.k, self.j), -2 * coef * self.bc)
        return A

    # ---- bump rules -------------------------------------------------------------------------
    def _g(self, x, x0, sig):
        d = ((x - x0 + self.N / 2) % self.N) - self.N / 2
        return np.exp(-d ** 2 / (2 * sig ** 2))

    def bump_scale(self, x0, sig, rule):
        g = lambda x: self._g(x, x0, sig)
        site = self.r == 0
        if rule == "mid":
            s = g(self.x0)
        elif rule in ("end", "crit"):
            s = 0.5 * (g(self.si) + g(self.si + self.r))
        elif rule == "smear":
            a = self.si.astype(float); b = a + self.r
            tot = np.zeros_like(a)
            for img in (-self.N, 0.0, self.N):                    # periodic images of the Gaussian
                c0 = x0 + img
                tot += sig * np.sqrt(np.pi / 2) * (erf((b - c0) / (np.sqrt(2) * sig)) - erf((a - c0) / (np.sqrt(2) * sig)))
            s = np.where(site, g(self.si), tot / np.maximum(self.r, 1))
        else:
            raise ValueError(rule)
        s = np.where(site, g(self.si), s) if rule != "smear" else s
        dc = s * self.c
        if rule == "crit":                                          # restore local balance h_i = (1/2) sum_r (J_{i,r} + J_{i-r,r})
            bond = ~site
            bal = np.zeros(self.N)
            np.add.at(bal, self.si[bond], 0.5 * dc[bond]); np.add.at(bal, self.sj[bond], 0.5 * dc[bond])
            dc = np.where(site, bal[self.si], dc)
        return dc                                                   # d(coefficient)/d eps for every term

    # ---- responses ----------------------------------------------------------------------------
    def dGamma(self, dc, rows=None):
        dA = self._assemble(dc)
        X = self.V.conj().T @ ((1j * dA) @ self.V)
        Y = self.F * X
        Vr = self.V if rows is None else self.V[rows]
        return self.s0 * np.real(1j * (Vr @ Y @ Vr.conj().T))

    @staticmethod
    def dS(GA, dGA):
        nu, U = np.linalg.eigh(1j * GA)
        nu = np.clip(nu, -1 + 1e-15, 1 - 1e-15)
        Mt = U.conj().T @ (1j * dGA) @ U
        return float(-0.5 * np.real(np.sum(np.arctanh(nu) * np.diag(Mt))))

    def interval(self, l):
        a = self.N // 2 - l // 2
        sites = np.arange(a, a + l)
        rows = np.concatenate([[2 * s, 2 * s + 1] for s in sites])
        return a, sites, rows, a - 0.5, a + l - 0.5

    def beta(self, x, A_, B_):
        N = self.N
        return (N / np.pi) * np.sin(np.pi * (x - A_) / N) * np.sin(np.pi * (B_ - x) / N) / np.sin(np.pi * (B_ - A_) / N)

    def beta_int(self, x1, x2, A_, B_):
        """Integral of beta over [x1, x2] (x1 <= x2 inside [A_, B_])."""
        N = self.N; pref = (N / np.pi) / np.sin(np.pi * (B_ - A_) / N)
        u = lambda x: np.pi * (2 * x - A_ - B_) / N
        return pref * 0.5 * ((N / (2 * np.pi)) * (np.sin(u(x2)) - np.sin(u(x1))) - np.cos(np.pi * (B_ - A_) / N) * (x2 - x1))

    def placement_weights(self, l, rule):
        """Weight of every term in K_geo (velocity not included)."""
        a, sites, rows, A_, B_ = self.interval(l)
        inA = lambda s: (s >= a) & (s < a + l)
        site = self.r == 0
        both = inA(self.si) & inA(self.sj) & ~self.wrap
        if rule == "mid":
            return np.where(both, self.beta(self.x0, A_, B_), 0.0)
        bt = lambda s: np.where(inA(s), self.beta(s.astype(float), A_, B_), 0.0)
        if rule == "split":
            wgt = 0.5 * (bt(self.si) + bt(self.sj))
            return np.where(site, bt(self.si), wgt)
        if rule == "smear":
            x1 = np.clip(self.si.astype(float), A_, B_); x2 = np.clip(self.si + self.r.astype(float), A_, B_)
            wgt = np.where(x2 > x1, self.beta_int(x1, x2, A_, B_), 0.0) / np.maximum(self.r, 1)
            return np.where(site, bt(self.si), wgt)
        raise ValueError(rule)

    def term_response(self, dG_full):
        """d<term>/d eps for every term (coefficient-free): Gamma_jk derivative times boundary sign."""
        return dG_full[self.j, self.k] * self.bc
