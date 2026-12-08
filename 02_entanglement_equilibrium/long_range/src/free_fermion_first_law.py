"""
Geometric entanglement first law on a free-fermion (Majorana) ring.

Model: H = i sum_i h a_{2i} a_{2i+1} + i sum_i sum_{r=1}^{r_max} J_r a_{2i+1} a_{2(i+r)}
       (antiperiodic fermion boundary conditions; with J_r = 0 for r >= 2 this is the
       Jordan-Wigner image of the transverse-field Ising ring -sum J X X - sum h Z,
       ground-state sector).  Criticality: h = sum_r J_r.
       Light-cone (Fermi) velocity at k -> 0: v = 2 sum_r r J_r.

Test: perturb every coupling by (1 + eps g(x)), g a Gaussian 'metric bump' centred at x0
(x = site for h-terms, bond midpoint i + r/2 for J_r terms). For an interval A of l sites,
compare  S'(A)  with  K'_geo = (2 pi / v) sum_{terms in A} beta(x) c0 dGamma_jk / d eps,
beta(x) = (N/pi) sin(pi (x-a)/N) sin(pi (b-x)/N) / sin(pi (b-a)/N)   (Bisognano-Wichmann on a ring),
a, b = interval endpoints at half-integer positions. A term is in A if both its sites are in A.
Derivatives: Richardson-extrapolated central differences (error O(eps^4)).
Mismatch = |S' - K'_geo| / |K'_geo|.

Validated: J_r = 0 (r >= 2) reproduces exact spin diagonalisation at N = 8 (energy 2e-15).
"""
import numpy as np

def couplings(N, J1=1.0, lam=0.0, alpha=np.inf, r_max=None):
    r_max = r_max or (N // 2 - 1)
    J = np.zeros(r_max + 1); J[1] = J1
    if lam != 0.0 and np.isfinite(alpha):
        r = np.arange(2, r_max + 1); J[2:] = lam * r ** (-alpha)
    h = J.sum()                                  # critical point
    v = 2 * np.sum(np.arange(r_max + 1) * J)     # k -> 0 velocity
    return J, h, v

def terms(N, J, h):
    """List of (j, k, c0, x_mid, site_i, site_j, wraps) for H = sum i c0 a_j a_k."""
    T = []
    for i in range(N):
        T.append((2 * i, 2 * i + 1, h, float(i), i, i, False))
    for r in range(1, len(J)):
        if J[r] == 0: continue
        for i in range(N):
            j = i + r; wraps = j >= N
            T.append((2 * i + 1, (2 * j) % (2 * N), J[r], i + r / 2.0, i, j % N, wraps))
    return T

def build_A(N, T, g=None, eps=0.0, bc=-1):
    A = np.zeros((2 * N, 2 * N))
    for (j, k, c, x, si, sj, wraps) in T:
        cc = c * (1 + eps * g(x)) if g is not None else c
        if wraps: cc *= bc
        A[j, k] += 2 * cc; A[k, j] -= 2 * cc
    return A

def ground_gamma(A):
    """Gamma_jk = i <a_j a_k> of the BdG vacuum."""
    w, V = np.linalg.eigh(1j * A)
    G = np.real(1j * (V @ np.diag(np.sign(w)) @ V.conj().T))
    E1, E2 = 0.25 * np.sum(A * G), -0.25 * np.sum(A * G)
    return G if E1 <= E2 else -G

def entropy(G, sites):
    ix = np.concatenate([[2 * s, 2 * s + 1] for s in sites])
    nu = np.linalg.eigvalsh(1j * G[np.ix_(ix, ix)]); nu = nu[nu > 0]
    p = np.clip((1 + nu) / 2, 1e-300, 1); q = np.clip((1 - nu) / 2, 1e-300, 1)
    return float(-np.sum(p * np.log(p) + q * np.log(q)))

def gaussian(N, x0, sig):
    return lambda x: np.exp(-(((x - x0 + N / 2) % N) - N / 2) ** 2 / (2 * sig ** 2))

def first_law(N, ls, where="inside", sig=2.0, lam=0.0, alpha=np.inf, e=2e-3, x0=None):
    """Mismatch for every interval length in ls (intervals centred on the ring centre).
    Bump inside: one set of perturbed ground states serves all l (bump at ring centre)."""
    J, h, v = couplings(N, lam=lam, alpha=alpha)
    T = terms(N, J, h)
    out = []
    def interval(l):
        a = N // 2 - l // 2; return list(range(a, a + l)), a - 0.5, a + l - 0.5
    cache = {}
    def gammas(x0_):
        if x0_ not in cache:
            g = gaussian(N, x0_, sig)
            cache.clear(); cache[x0_] = {s: ground_gamma(build_A(N, T, g, s)) for s in (e, -e, 2 * e, -2 * e)}
        return cache[x0_]
    for l in ls:
        sites, A_, B_ = interval(l); inside = set(sites)
        xc = (A_ + B_) / 2
        x0_ = xc if where == "inside" else (B_ + l / 2 + 3 * sig if x0 is None else x0)
        Gs = gammas(x0_)
        beta = lambda x: (N / np.pi) * np.sin(np.pi * (x - A_) / N) * np.sin(np.pi * (B_ - x) / N) / np.sin(np.pi * (B_ - A_) / N)
        TA = [(j, k, c, x) for (j, k, c, x, si, sj, wr) in T if si in inside and sj in inside and not wr]
        jj = np.array([t[0] for t in TA]); kk = np.array([t[1] for t in TA])
        wts = np.array([beta(t[3]) * t[2] for t in TA])
        def SK(G):
            return entropy(G, sites), (2 * np.pi / v) * np.sum(wts * G[jj, kk])
        val = {s: SK(G) for s, G in Gs.items()}
        d1 = [(val[e][i] - val[-e][i]) / (2 * e) for i in (0, 1)]
        d2 = [(val[2 * e][i] - val[-2 * e][i]) / (4 * e) for i in (0, 1)]
        dS, dK = [(4 * a - b) / 3 for a, b in zip(d1, d2)]
        out.append(dict(N=N, l=l, where=where, sig=sig, lam=lam, alpha=alpha, v=v, dS=dS, dK=dK,
                        mismatch=abs(dS - dK) / abs(dK)))
    return out

def central_charge(N, lam=0.0, alpha=np.inf, lmin=8):
    """c from S(l) = (c/3) ln[(N/pi) sin(pi l/N)] + c1, fitted for lmin <= l <= N/2."""
    J, h, v = couplings(N, lam=lam, alpha=alpha)
    G = ground_gamma(build_A(N, terms(N, J, h)))
    ls = np.unique(np.linspace(lmin, N // 2, 16).astype(int))
    S = [entropy(G, list(range(l))) for l in ls]
    x = np.log(N / np.pi * np.sin(np.pi * ls / N))
    return 3 * np.polyfit(x, S, 1)[0]
