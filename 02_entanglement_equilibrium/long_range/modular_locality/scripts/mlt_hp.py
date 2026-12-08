"""High-precision restricted Majorana correlation matrix and exact modular kernel for the long-range Majorana ring
of 02_entanglement_equilibrium/long_range/src/free_fermion_first_law.py.

Model (same as the repo): H = i sum_i h x_i y_i + i sum_i sum_{r=1}^{r_max} J_r y_i x_{i+r},  x_i = a_{2i}, y_i = a_{2i+1},
antiperiodic fermion boundary conditions, J_1 = 1, J_r = lam r^-alpha (r >= 2), r_max = N/2 - 1, h = sum_r J_r (critical).

Ground state (derived from the repo's convention Gamma_jk = i<a_j a_k>, G = i sign(iA), sign fixed by the energy):
   Gamma_{x_m, y_n} = G(m - n) = -(1/N) sum_k e^{i k (m-n)} ahat(k)/|ahat(k)|,  k = 2 pi (n + 1/2)/N,
   ahat(k) = 2 (h - sum_r J_r e^{-i k r}),   Gamma_{xx} = Gamma_{yy} = 0.
Exact modular kernel: rho_A ~ exp(-K), K = (i/4) sum_jk W_jk a_j a_k,  W = 2 i artanh(i Gamma_A)  (real antisymmetric).
With this convention the exact first law reads  dS = (1/4) sum_jk W_jk dGamma_jk  (identical to the repo's
S' = -(1/2) tr[artanh(i Gamma_A) i dGamma_A]).
All arithmetic here uses python-flint ball arithmetic (arb/acb) at a user-chosen precision in bits.
"""
import numpy as np
import flint
from flint import arb, acb, arb_mat, acb_mat


def couplings_hp(N, lam, alpha, prec):
    flint.ctx.prec = prec
    rmax = N // 2 - 1
    J = [arb(0)] * (rmax + 1)
    J[1] = arb(1)
    if lam != 0.0 and np.isfinite(alpha):
        lam_a = arb(str(lam)); al = arb(str(alpha))
        for r in range(2, rmax + 1):
            J[r] = lam_a * arb(r) ** (-al)
    h = sum(J[1:], arb(0))
    v = 2 * sum((arb(r) * J[r] for r in range(1, rmax + 1)), arb(0))
    return J, h, v


def gamma_profile_hp(N, lam, alpha, dmax, prec):
    """G(d) for d = -dmax..dmax as a list of arb (index d + dmax).
    Phases k r / pi = (2n+1) r / N are exact rationals; sin/cos via arb.sin_cos_pi (no ball-radius blow-up)."""
    flint.ctx.prec = prec
    J, h, v = couplings_hp(N, lam, alpha, prec)
    rmax = len(J) - 1
    rs = [r for r in range(1, rmax + 1) if not (J[r] == 0)]
    G = [arb(0)] * (2 * dmax + 1)
    # pair k and -k: contribution 2 Re(e^{ikd} u(k)) for k = pi (2n+1)/N in (0, pi)
    for n in range(N // 2):
        re = h; im = arb(0)
        for r in rs:
            s_, c_ = arb(flint.fmpq((2 * n + 1) * r, N)).sin_cos_pi()
            re = re - J[r] * c_          # ahat/2 = h - sum J_r (cos kr - i sin kr)
            im = im + J[r] * s_
        mod = (re * re + im * im).sqrt()
        ur, ui = re / mod, im / mod      # u = ahat/|ahat|
        for d in range(-dmax, dmax + 1):
            sd, cd = arb(flint.fmpq((2 * n + 1) * d, N)).sin_cos_pi()
            G[d + dmax] += 2 * (cd * ur - sd * ui)     # Re(e^{ikd} u)
    G = [-g / N for g in G]
    return G, v


def gamma_A_hp(G, dmax, l):
    """2l x 2l restricted Gamma (Majorana order x_0, y_0, x_1, y_1, ...) as arb_mat."""
    M = arb_mat(2 * l, 2 * l)
    for i in range(l):
        for j in range(l):
            g = G[(i - j) + dmax]
            M[2 * i, 2 * j + 1] = g
            M[2 * j + 1, 2 * i] = -g
    return M


def exact_kernel_hp(GA, prec):
    """W = 2 i artanh(i Gamma_A) via ball-arithmetic eigendecomposition of i Gamma_A.
    Returns W (numpy float64), entanglement energies eps (= 2 artanh nu, sorted), and the maximal error radius of W."""
    flint.ctx.prec = prec
    n = GA.nrows()
    M = acb_mat(n, n)
    for i in range(n):
        for j in range(n):
            M[i, j] = acb(0, 1) * GA[i, j]
    E, L, R = M.eig(left=True, right=True, algorithm=None)
    nu = [e.real for e in E]
    at = []
    for x in nu:
        at.append(((1 + x) / (1 - x)).log() / 2)
    D = acb_mat(n, n)
    for i in range(n):
        D[i, i] = acb(0, 2) * at[i]
    # L rows are left eigenvectors with L R = 1 (flint normalises L as R^-1)
    Wc = R * D * L
    W = np.zeros((n, n)); rad = 0.0; imax = 0.0
    for i in range(n):
        for j in range(n):
            c = Wc[i, j]
            W[i, j] = float(c.real.mid())
            rad = max(rad, float(c.real.rad()))
            imax = max(imax, abs(float(c.imag.mid())))
    om = np.array([2 * float(a.mid()) for a in at])          # signed entanglement energies, om_k = 2 artanh(nu_k)
    U = np.zeros((n, n), complex)
    for c in range(n):
        nrm = sum(((R[i, c].real * R[i, c].real + R[i, c].imag * R[i, c].imag) for i in range(n)), arb(0)).sqrt()
        for i in range(n):
            z = R[i, c] / nrm
            U[i, c] = complex(float(z.real.mid()), float(z.imag.mid()))
    eps = np.sort(om)
    return dict(W=W, eps=eps, rad=rad, imax=imax, Wc=Wc, U=U, om=om)


def gamma_from_kernel_hp(W, prec):
    """Gamma_A (arb_mat) of the Gaussian state with kernel W (double entries taken as exact):
    i Gamma = tanh(Omega/2), Omega = -i W, via ball-arithmetic eigendecomposition."""
    flint.ctx.prec = prec
    n = W.shape[0]
    Om = acb_mat(n, n)
    for i in range(n):
        for j in range(n):
            Om[i, j] = acb(0, -float(W[i, j]))
    E, L, R = Om.eig(left=True, right=True)
    D = acb_mat(n, n)
    for i in range(n):
        D[i, i] = (E[i].real / 2).tanh()
    T = R * D * L                       # = i Gamma
    GA = arb_mat(n, n)
    for i in range(n):
        for j in range(n):
            GA[i, j] = T[i, j].imag                  # Gamma = -i T, whose real part is Im(T)
    return GA, T


def wc_minus_double(Wc, W):
    """max |Wc - W| over entries, Wc an acb_mat, W exact doubles (upper bound of the ball)."""
    n = W.shape[0]; mx = 0.0
    for i in range(n):
        for j in range(n):
            mx = max(mx, float((Wc[i, j] - acb(float(W[i, j]))).abs_upper()))
    return mx


def tanh_map_check(Wc, GA, prec):
    """|| i tanh-map(W) - Gamma_A ||_max: Gamma_A = -i tanh(-i W / 2)? Verified numerically: i Gamma = tanh(-i W/2)."""
    flint.ctx.prec = prec
    n = GA.nrows()
    Om = acb_mat(n, n)
    for i in range(n):
        for j in range(n):
            Om[i, j] = acb(0, -1) * Wc[i, j] / 2
    E, L, R = Om.eig(left=True, right=True)
    D = acb_mat(n, n)
    for i in range(n):
        D[i, i] = E[i].tanh()
    T = R * D * L                    # should equal i Gamma_A
    mx = 0.0
    for i in range(n):
        for j in range(n):
            mx = max(mx, abs(float((T[i, j] - acb(0, 1) * GA[i, j]).mid().abs_upper())))
    return mx
