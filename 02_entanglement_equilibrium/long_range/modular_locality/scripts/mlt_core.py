"""Kernel-level locality test: core linear algebra (double precision, on top of the high-precision kernel of mlt_hp).

Conventions (checked numerically against the repo, see modular_locality_test.py gates):
  K_A = (i/4) sum_jk W_jk a_j a_k,  first law  dS = (1/4) <W_exact, dGamma>_F,  K'_BW = (1/4) <W_BW, dGamma>_F.
  Hamiltonian term t = i c_t a_j a_k (j < k in the repo's ordering) contributes W_jk = 2 c_t, W_kj = -2 c_t.
  BW kernel (repo P_mid placement):  W_BW = (2 pi / v) sum_x beta(x) E_x,   E_x = sum_{t in A, x_t = x} 2 c_t (e_jk - e_kj).
  Local-reweighting subspace  L = span{E_x : x = midpoint positions in A}  (2l - 1 directions).
Metrics on antisymmetric kernels:
  'bkm'  : G(A, B) = (1/4) sum_kk' conj(A~_kk') F_kk' B~_kk',  A~ = U^dag (-i A) U,  i Gamma_A = U diag(nu) U^dag,
           F_kk' = (nu_k - nu_k') / (om_k - om_k'),  om = 2 artanh(nu)   (Hessian of the relative entropy = BKM metric).
           Then |(1/4)<A, dGamma>| <= ||A||_G ||dW||_G for any perturbation (Cauchy-Schwarz).
  'frob' : (1/2) sum_jk A_jk B_jk (entrywise).
"""
import numpy as np


def terms_in_A(ring, l):
    a, sites, rows, A_, B_ = ring.interval(l)
    inA = (ring.si >= a) & (ring.si < a + l) & (ring.sj >= a) & (ring.sj < a + l) & ~ring.wrap
    pos = {r_: n for n, r_ in enumerate(rows)}
    p = np.array([pos[x] for x in ring.j[inA]]); q = np.array([pos[x] for x in ring.k[inA]])
    return dict(p=p, q=q, c=ring.c[inA], x=ring.x0[inA], r=ring.r[inA], a=a, A=A_, B=B_, rows=rows)


def antisym(n, p, q, vals):
    M = np.zeros((n, n))
    np.add.at(M, (p, q), vals); np.add.at(M, (q, p), -vals)
    return M


def local_basis(ring, l):
    T = terms_in_A(ring, l); n = 2 * l
    X = np.unique(T["x"])
    E = np.zeros((len(X), n, n))
    ix = np.searchsorted(X, T["x"])
    for m in range(len(X)):
        s = ix == m
        E[m] = antisym(n, T["p"][s], T["q"][s], 2 * T["c"][s])
    return X, E, T


def bw_kernel(ring, l):
    X, E, T = local_basis(ring, l)
    beta = ring.beta(X, T["A"], T["B"])
    return (2 * np.pi / ring.v) * np.tensordot(beta, E, axes=1), X, beta, E, T


class Metric:
    def __init__(self, kind, U=None, om=None):
        self.kind = kind
        if kind == "bkm":
            self.U = U; self.om = om
            a = om[:, None] / 2; b = om[None, :] / 2
            d = om[:, None] - om[None, :]
            with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
                # tanh a - tanh b = sinh(a - b) / (cosh a cosh b): stable for large same-sign arguments
                F = np.sinh(a - b) / (np.cosh(a) * np.cosh(b)) / d
            diag = 0.5 / np.cosh(om / 2) ** 2
            same = np.abs(d) < 1e-12 * (1 + np.abs(om[:, None]))
            F = np.where(same, 0.5 * (diag[:, None] + diag[None, :]), F)
            self.F = F

    def tilde(self, A):
        return self.U.conj().T @ (-1j * A) @ self.U

    def gram(self, basis):
        """Gram matrix of a stack of kernels (m, n, n)."""
        if self.kind == "frob":
            V = basis.reshape(len(basis), -1)
            return 0.5 * V @ V.T
        Ts = np.array([self.tilde(B) for B in basis])
        Vs = Ts.reshape(len(basis), -1); Fw = self.F.reshape(-1)
        return 0.25 * np.real(Vs.conj() @ (Fw[:, None] * Vs.T))

    def inner(self, basis, A):
        if self.kind == "frob":
            return 0.5 * basis.reshape(len(basis), -1) @ A.reshape(-1)
        At = self.tilde(A).reshape(-1); Fw = self.F.reshape(-1)
        return np.array([0.25 * np.real(np.sum(self.tilde(B).reshape(-1).conj() * Fw * At)) for B in basis])

    def norm(self, A):
        if self.kind == "frob":
            return np.sqrt(0.5 * np.sum(A * A))
        At = self.tilde(A)
        return np.sqrt(max(0.25 * np.real(np.sum(np.abs(At) ** 2 * self.F)), 0.0))


def project(metric, E, dW, gram=None):
    """Orthogonal projection (in the given metric) of dW onto span(E). Returns coefficients, local part, remainder,
    and the relative solve residual."""
    Gm = metric.gram(E) if gram is None else gram
    b = metric.inner(E, dW)
    coef, *_ = np.linalg.lstsq(Gm, b, rcond=None)
    loc = np.tensordot(coef, E, axes=1)
    rel_solve = np.linalg.norm(Gm @ coef - b) / max(np.linalg.norm(b), 1e-300)
    return coef, loc, dW - loc, rel_solve, np.linalg.cond(Gm)


def pairing(K, dG):
    """(1/4) <K, dGamma>_F for a stack dG (m, n, n) or a single matrix."""
    return 0.25 * np.tensordot(dG, K, axes=([-2, -1], [0, 1]))


def separation_labels(ring, l):
    """Site separation d and an on-H-support flag for every Majorana pair (p, q) of A (local indices)."""
    n = 2 * l
    site = np.arange(n) // 2
    d = np.abs(site[:, None] - site[None, :])
    T = terms_in_A(ring, l)
    sup = np.zeros((n, n), bool)
    sup[T["p"], T["q"]] = True; sup[T["q"], T["p"]] = True
    return d, sup


def pairing_by_separation(K, dG, d, l):
    """Exact split of (1/4)<K, dGamma> by site separation: returns array (..., l) summing to pairing(K, dG)."""
    P = 0.25 * dG * K
    out = np.zeros(P.shape[:-2] + (l,))
    for s in range(l):
        out[..., s] = P[..., d == s].sum(-1)
    return out


# ---------------------------------------------------------------------------------------------------------------
# Range analysis: nested BKM projections onto L_D = L (+) {all kernels with site separation <= D}
# ---------------------------------------------------------------------------------------------------------------
def pair_list(l):
    n = 2 * l
    p, q = np.triu_indices(n, 1)
    d = np.abs(p // 2 - q // 2)
    return p, q, d


def vec(K, p, q):
    return K[p, q]


def unvec(v, p, q, n):
    M = np.zeros((n, n)); M[p, q] = v; M[q, p] = -v
    return M


def bkm_full_gram(U, F, l, batch=256):
    """G_{(pq),(rs)} = G(e_pq - e_qp, e_rs - e_sr) for all pairs p<q, r<s  (BKM metric of mlt_core.Metric)."""
    n = 2 * l
    p, q, d = pair_list(l)
    P = len(p)
    G = np.zeros((P, P))
    Uc = U.conj()
    UH = U.conj().T
    for s0 in range(0, P, batch):
        r_ = p[s0:s0 + batch]; s_ = q[s0:s0 + batch]
        # U^dag (-i (e_rs - e_sr)) U = -i (outer(conj U[r], U[s]) - outer(conj U[s], U[r]))
        Bt = -1j * (Uc[r_][:, :, None] * U[s_][:, None, :] - Uc[s_][:, :, None] * U[r_][:, None, :])
        T = U[None] @ (F[None] * Bt) @ UH[None]                 # T(B) = U (F o B~) U^dag
        G[:, s0:s0 + batch] = (-0.5 * np.imag(T[:, p, q])).T
    return 0.5 * (G + G.T), p, q, d


def nested_range_projection(Gf, p, q, d, Evecs, w, Ds, rcond=1e-13):
    """For each D in Ds: BKM projection of the kernel vector w onto L_D = span(E) + coord(d <= D);
    returns dict D -> remainder vector.  Evecs: (m, P) local-basis vectors.  Pseudo-inverse with relative cutoff rcond."""
    out = {}
    Gw = Gf @ w
    GE = Gf @ Evecs.T                                            # (P, m)
    for D in Ds:
        Q = np.where(d <= D)[0]
        Ered = Evecs.copy(); Ered[:, Q] = 0.0
        keep = np.linalg.norm(Ered, axis=1) > 0
        Ered = Ered[keep]
        GEr = Gf @ Ered.T if keep.sum() < len(keep) or len(Q) > 0 else GE
        k1 = len(Q); k2 = len(Ered)
        Gram = np.zeros((k1 + k2, k1 + k2))
        Gram[:k1, :k1] = Gf[np.ix_(Q, Q)]
        Gram[:k1, k1:] = GEr[Q]
        Gram[k1:, :k1] = GEr[Q].T
        Gram[k1:, k1:] = Ered @ GEr
        rhs = np.concatenate([Gw[Q], Ered @ Gw])
        ev, V = np.linalg.eigh(Gram)
        keepv = ev > rcond * ev.max()
        c = V[:, keepv] @ ((V[:, keepv].T @ rhs) / ev[keepv])
        proj = np.zeros_like(w); proj[Q] += c[:k1]; proj += Ered.T @ c[k1:]
        out[D] = w - proj
    return out
