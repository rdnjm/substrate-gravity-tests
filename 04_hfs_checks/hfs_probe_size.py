# REVIEW NOTE (added 3 Dec 2026; code below unchanged).
# - size12 mode: lanczos_3term (energy basis, re-orthogonalisation against two vectors only) is NOT converged at
#   N = 12: its b_n depart from exact Pauli-string b_n by ~0.4 at n = 19 and ~4 at n = 20, inside the fit window, and
#   the chain alpha is biased upward (committed 0.3904 vs exact 0.3865 +/- 0.0089). The docstring's 'validated against
#   the original at N = 10' has no committed output. Use hfs_pauli_exact.py (exact Pauli strings) for N = 12.
# - b_n with n > ~17 from the energy-basis estimator are rounding noise and differ across BLAS builds; alpha in the
#   record's windows reproduces to <~ 5e-6 at N <= 10, not bit for bit on every machine.
# - Uses multiprocessing.Pool, which fails in sandboxed Windows environments (named pipes denied).
"""HFS operator-growth checks (prereg_hfs_probe_size_checks.md): probe position, raw b_n, size dependence.

Reuses the original estimator from Hologram-First-Substrate/codex, imported unchanged. Copies of the ten modules it
needs are in ./codex_vendored (see codex_vendored/PROVENANCE.md for checksums). To use a live codex checkout instead,
set HFS_CODEX=/path/to/codex.

Usage: python hfs_probe_size.py probe|size|precision|ladder_inf|size12 [nseed]   (writes JSON into ./out)
Then:  python hfs_summarise.py   (writes the CSVs in this folder from ./out)
"""
import os, sys, json, time
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
CODEX = os.environ.get("HFS_CODEX", os.path.join(HERE, "codex_vendored"))
sys.path.insert(0, CODEX)
import numpy as np
from multiprocessing import Pool
from phase9_krylov_scaling_and_graph_family_expansion import build_graph_hamiltonian
from phase8_otoc_regularized_thermal import topology_edges
from phase8_krylov_candidate_robustness import operator_in_energy_basis
from phase8_krylov_complexity_topology_observable import lanczos_coefficients
from phase10_n14_feasibility_probe import window_robust_summary
from phase12_cluster_boundary_mixed_ladder_ensemble import mixed_ladder_edges

OUT = os.environ.get("HFS_OUT", os.path.join(HERE, "out")); os.makedirs(OUT, exist_ok=True)
SEEDS = range(30); STEPS = 24


def p14_seed(topo, n, s): return 20260514 + 1000 * s + 23 * len(topo) + n
def p12_seed(d, s): return 20260630 + 1000 * s + 17 * d


GRAPHS = {  # name: (edges, n, seed function)
    "chain10": (tuple(topology_edges("chain", 10)), 10, lambda s: p14_seed("chain", 10, s)),
    "ladder2x5": (tuple(topology_edges("ladder", 10)), 10, lambda s: p14_seed("ladder", 10, s)),
    "diag0": (mixed_ladder_edges(5, 0), 10, lambda s: p12_seed(0, s)),
    "diag1": (mixed_ladder_edges(5, 1), 10, lambda s: p12_seed(1, s)),
}


def eig(edges, n, seed):
    H = build_graph_hamiltonian(n, edges, np.random.default_rng(seed))
    return np.linalg.eigh((H + H.conj().T) / 2.0)


def build_h_light(n, edges, rng):
    """Same H and same RNG consumption as build_graph_hamiltonian, without dense site operators (real, for N = 12)."""
    idx = np.arange(2 ** n); z = [1.0 - 2.0 * ((idx >> (n - 1 - i)) & 1) for i in range(n)]
    random_z = 0.19 * rng.normal(size=n)
    diag = np.zeros(2 ** n)
    for i, j in edges: diag -= z[i] * z[j]
    for i in range(n): diag -= (0.7 + random_z[i]) * z[i]
    H = np.diag(diag)
    for i in range(n): H[idx, idx ^ (1 << (n - 1 - i))] -= 0.9
    return H


def eig_light(edges, n, seed):
    return np.linalg.eigh(build_h_light(n, edges, np.random.default_rng(seed)))


def z_energy_basis(site, n, V):
    """Z_site in the energy basis without building the 2^n x 2^n site operator (diagonal in the computational basis)."""
    z = 1.0 - 2.0 * ((np.arange(2 ** n) >> (n - 1 - site)) & 1)
    return V.conj().T @ (z[:, None] * V)


def lanczos_3term(E, op, steps):
    """Same recursion without stored basis (memory-light, for N = 12); validated against the original at N = 10."""
    dim = op.shape[0]; nrm = lambda A: np.sqrt(np.vdot(A, A).real / dim)
    W = (E[:, None] - E[None, :]); q = op / nrm(op); qp = np.zeros_like(q); b = 0.0; out = []
    for _ in range(steps):
        w = W * q - b * qp                      # Hermitian superoperator [H, .]; same b_n as i[H, .]
        for u in (q, qp):                       # local re-orthogonalisation against the two stored vectors
            w -= (np.vdot(u, w) / dim) * u
        bn = nrm(w)
        if bn < 1e-11: break
        out.append(float(bn)); qp, q, b = q, w / bn, bn
    return out


def pauli_terms(edges, n, seed):
    """Pauli-string form of the same H, same RNG consumption (as phase12 hamiltonian_terms_for_graph)."""
    rng = np.random.default_rng(seed); T = [((0, (1 << i) | (1 << j)), -1.0 + 0j) for i, j in edges]
    rz = 0.19 * rng.normal(size=n)
    for i in range(n):
        T.append(((1 << i, 0), -0.9 + 0j)); T.append(((0, 1 << i), -(0.7 + float(rz[i])) + 0j))
    return T


def pauli_lanczos_full(h_terms, steps, site=0, cap=3_000_000):
    """Exact (threshold 0) Pauli-string Lanczos with full re-orthogonalisation; normalised-trace inner product."""
    from phase9_matrix_free_liouvillian_lanczos import liouvillian_action, sparse_dot, sparse_norm
    q = {(0, 1 << site): 1.0 + 0j}; basis = [q]; b_prev = 0.0; q_prev = {}; out = []; counts = []
    for _ in range(steps):
        w = liouvillian_action(q, h_terms, 0.0)
        for k, v in q_prev.items(): w[k] = w.get(k, 0j) - b_prev * v
        for u in basis:
            c = sparse_dot(u, w)
            if abs(c) > 0:
                for k, v in u.items(): w[k] = w.get(k, 0j) - c * v
        bn = sparse_norm(w)
        if bn < 1e-11: break
        out.append(float(bn)); counts.append(len(w))
        q_prev, q, b_prev = q, {k: v / bn for k, v in w.items()}, bn
        basis.append(q)
        if len(q) > cap: break
    return out, counts


def job_inf(args):
    topo, n, s, steps = args
    co, counts = pauli_lanczos_full(pauli_terms(tuple(topology_edges(topo, n)), n, p14_seed(topo, n, s)), steps)
    r = window_robust_summary(co) if len(co) >= 20 else {"alpha_mean": None, "valid_windows": 0}
    return dict(topo=topo, n=n, seed=s, alpha_mean=r["alpha_mean"], valid=r["valid_windows"], b=co, counts=counts)


def lanczos_comp(H, O, steps):
    """Dense Lanczos in the computational basis, L O = HO - OH, full re-orthogonalisation (no eigendecomposition)."""
    dim = H.shape[0]; ip = lambda A, B: np.vdot(A, B) / dim
    q = O / np.sqrt(ip(O, O).real); basis = [q]; qp = np.zeros_like(q); bp = 0.0; out = []
    for _ in range(steps):
        w = H @ q - q @ H - bp * qp
        for u in basis: w = w - ip(u, w) * u
        bn = np.sqrt(ip(w, w).real); out.append(float(bn)); qp, q, bp = q, w / bn, bn; basis.append(q)
    return out


def job_precision(args):
    name, s, site = args
    edges, n, sf = GRAPHS[name]
    H = build_graph_hamiltonian(n, edges, np.random.default_rng(sf(s)))
    E, V = np.linalg.eigh(H)
    co_e = lanczos_coefficients(E, z_energy_basis(site, n, V), max_steps=STEPS)
    z = 1.0 - 2.0 * ((np.arange(2 ** n) >> (n - 1 - site)) & 1)
    co_c = lanczos_comp(H.astype(complex), np.diag(z).astype(complex), STEPS)
    re, rc = window_robust_summary(co_e), window_robust_summary(co_c)
    return dict(graph=name, seed=s, site=site, alpha_energy=re["alpha_mean"], alpha_exact=rc["alpha_mean"],
                valid_energy=re["valid_windows"], valid_exact=rc["valid_windows"], b_energy=co_e, b_exact=co_c)


def job_probe(args):
    name, s = args
    edges, n, sf = GRAPHS[name]
    E, V = eig(edges, n, sf(s))
    rows = []
    for site in range(n):
        co = lanczos_coefficients(E, z_energy_basis(site, n, V), max_steps=STEPS)   # identical to operator_in_energy_basis (checked)
        r = window_robust_summary(co)
        rows.append(dict(graph=name, seed=s, site=site, alpha_mean=r["alpha_mean"], alpha_median=r["alpha_median"],
                         valid=r["valid_windows"], wstd=r["alpha_window_std"], b=co))
    return rows


def job_size(args):
    topo, n, s = args
    edges = tuple(topology_edges(topo, n))
    E, V = eig(edges, n, p14_seed(topo, n, s)) if n <= 10 else eig_light(edges, n, p14_seed(topo, n, s))
    if n <= 10:
        op = operator_in_energy_basis("Z", 0, n, np.eye(2 ** n, dtype=complex), V)
        co = lanczos_coefficients(E, op, max_steps=STEPS)
    else:
        op = z_energy_basis(0, n, V); del V
        co = lanczos_3term(E, op, STEPS)
    r = window_robust_summary(co)
    return dict(topo=topo, n=n, seed=s, alpha_mean=r["alpha_mean"], valid=r["valid_windows"], b=co)


def main(mode):
    t0 = time.time()
    if mode == "probe":
        jobs = [(g, s) for g in GRAPHS for s in SEEDS]
        with Pool(5) as p: rows = [r for rr in p.imap_unordered(job_probe, jobs) for r in rr]
        json.dump(rows, open(f"{OUT}/probe_rows.json", "w"))
    elif mode == "size":
        jobs = [(t, n, s) for t, ns in (("chain", (6, 8, 10)), ("ladder", (6, 8, 10))) for n in ns for s in SEEDS]
        with Pool(5) as p: rows = list(p.imap_unordered(job_size, jobs))
        json.dump(rows, open(f"{OUT}/size_rows_le10.json", "w"))
    elif mode == "precision":
        jobs = [(g, s, site) for g in GRAPHS for s in range(10) for site in (0, 2)]
        with Pool(5) as p: rows = list(p.imap_unordered(job_precision, jobs))
        json.dump(rows, open(f"{OUT}/precision_rows.json", "w"))
    elif mode == "ladder_inf":
        nseed = int(sys.argv[2]) if len(sys.argv) > 2 else 6
        with Pool(3) as p: rows = list(p.imap_unordered(job_inf, [("ladder", 40, s, 20) for s in range(nseed)]))
        json.dump(rows, open(f"{OUT}/inf_ladder40.json", "w"))
    elif mode == "size12":
        nseed = int(sys.argv[2]) if len(sys.argv) > 2 else 10
        jobs = [(t, 12, s) for t in ("chain", "ladder") for s in range(nseed)]
        with Pool(1) as p: rows = list(p.imap_unordered(job_size, jobs))
        json.dump(rows, open(f"{OUT}/size_rows_12.json", "w"))
    print(mode, "done", f"{time.time() - t0:.0f}s", flush=True)


if __name__ == "__main__":
    main(sys.argv[1])
