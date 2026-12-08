"""Phase 9 matrix-free Pauli-string Liouvillian Lanczos.

This artifact replaces dense operator matrices with sparse Pauli-string
vectors.  It first checks equivalence against the dense N=8 Krylov pipeline;
only then does it report an N=12 scaling probe.
"""

from __future__ import annotations

import json
import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from phase8_krylov_candidate_robustness import cached_site_ops, mean_std_sem
from phase8_krylov_complexity_topology_observable import fit_lanczos, lanczos_coefficients


PauliKey = tuple[int, int]  # (x_mask, z_mask), representing X^x Z^z.
SparseOp = dict[PauliKey, complex]
HamTerm = tuple[PauliKey, complex]


@dataclass(frozen=True)
class SparseRow:
    track: str
    topology: str
    n_qubits: int
    seed: int
    threshold: float
    fit_valid: bool
    alpha: float | None
    gamma: float | None
    r_squared: float | None
    lanczos_count: int
    max_terms: int
    final_terms: int
    status: str


def parity(value: int) -> int:
    return int(value.bit_count() & 1)


def multiply_key(left: PauliKey, right: PauliKey) -> tuple[PauliKey, int]:
    x1, z1 = left
    x2, z2 = right
    phase = -1 if parity(z1 & x2) else 1
    return (x1 ^ x2, z1 ^ z2), phase


def commutator_key(left: PauliKey, right: PauliKey) -> tuple[PauliKey, int] | None:
    key_lr, phase_lr = multiply_key(left, right)
    _, phase_rl = multiply_key(right, left)
    coeff = phase_lr - phase_rl
    if coeff == 0:
        return None
    return key_lr, coeff


def sparse_dot(left: SparseOp, right: SparseOp) -> complex:
    if len(left) > len(right):
        left, right = right, left
        return np.conjugate(sparse_dot(left, right))
    total = 0.0 + 0.0j
    for key, value in left.items():
        if key in right:
            total += np.conjugate(value) * right[key]
    return total


def sparse_norm(op: SparseOp) -> float:
    return float(math.sqrt(max(0.0, sparse_dot(op, op).real)))


def sparse_add_scaled(target: SparseOp, source: SparseOp, scale: complex, threshold: float) -> None:
    if abs(scale) <= threshold:
        return
    for key, value in source.items():
        new_value = target.get(key, 0.0 + 0.0j) + scale * value
        if abs(new_value) <= threshold:
            target.pop(key, None)
        else:
            target[key] = new_value


def sparse_scaled(source: SparseOp, scale: complex, threshold: float) -> SparseOp:
    return {key: scale * value for key, value in source.items() if abs(scale * value) > threshold}


def liouvillian_action(op: SparseOp, h_terms: list[HamTerm], threshold: float) -> SparseOp:
    out: SparseOp = {}
    for h_key, h_coeff in h_terms:
        for op_key, op_coeff in op.items():
            comm = commutator_key(h_key, op_key)
            if comm is None:
                continue
            new_key, comm_coeff = comm
            value = 1j * h_coeff * op_coeff * comm_coeff
            if abs(value) <= threshold:
                continue
            out[new_key] = out.get(new_key, 0.0 + 0.0j) + value
            if abs(out[new_key]) <= threshold:
                out.pop(new_key, None)
    return out


def sparse_lanczos(
    h_terms: list[HamTerm],
    initial: SparseOp,
    *,
    max_steps: int,
    threshold: float,
    max_active_terms: int = 800_000,
) -> tuple[list[float], int, int, bool]:
    norm = sparse_norm(initial)
    if norm <= threshold:
        return [], 0, 0, False
    q = sparse_scaled(initial, 1.0 / norm, threshold)
    q_prev: SparseOp = {}
    basis: list[SparseOp] = [q.copy()]
    b_prev = 0.0
    coefficients: list[float] = []
    max_terms = len(q)
    hit_cap = False

    for _ in range(max_steps):
        work = liouvillian_action(q, h_terms, threshold)
        sparse_add_scaled(work, q_prev, -b_prev, threshold)
        for vec in basis:
            overlap = sparse_dot(vec, work)
            sparse_add_scaled(work, vec, -overlap, threshold)
        b_next = sparse_norm(work)
        if not np.isfinite(b_next) or b_next <= threshold:
            break
        coefficients.append(float(b_next))
        q_prev = q
        q = sparse_scaled(work, 1.0 / b_next, threshold)
        if len(q) > max_active_terms:
            max_terms = max(max_terms, len(q))
            hit_cap = True
            break
        basis.append(q.copy())
        b_prev = b_next
        max_terms = max(max_terms, len(q))
    return coefficients, max_terms, len(q), hit_cap


def topology_edges(topology: str, n_qubits: int) -> tuple[tuple[int, int], ...]:
    if topology == "chain":
        return tuple((idx, idx + 1) for idx in range(n_qubits - 1))
    if topology == "ring":
        return tuple((idx, (idx + 1) % n_qubits) for idx in range(n_qubits))
    if topology == "ladder":
        if n_qubits % 2:
            raise ValueError("ladder requires even N")
        half = n_qubits // 2
        return tuple(
            list((idx, idx + 1) for idx in range(half - 1))
            + list((half + idx, half + idx + 1) for idx in range(half - 1))
            + list((idx, half + idx) for idx in range(half))
        )
    raise ValueError(f"unknown topology {topology}")


def hamiltonian_terms(
    n_qubits: int,
    topology: str,
    seed: int,
) -> list[HamTerm]:
    rng = np.random.default_rng(20260514 + 1000 * seed + 23 * len(topology) + n_qubits)
    terms: list[HamTerm] = []
    for i, j in topology_edges(topology, n_qubits):
        terms.append(((0, (1 << i) | (1 << j)), -1.0 + 0.0j))
    random_z = 0.19 * rng.normal(size=n_qubits)
    for idx in range(n_qubits):
        terms.append(((1 << idx, 0), -0.9 + 0.0j))
        terms.append(((0, 1 << idx), -(0.7 + float(random_z[idx])) + 0.0j))
    return terms


def dense_hamiltonian_from_terms(n_qubits: int, h_terms: list[HamTerm]) -> np.ndarray:
    xs, _, zs = cached_site_ops(n_qubits)
    dim = 2**n_qubits
    hamiltonian = np.zeros((dim, dim), dtype=complex)
    for (x_mask, z_mask), coeff in h_terms:
        mat = np.eye(dim, dtype=complex)
        for idx in range(n_qubits):
            if x_mask & (1 << idx):
                mat = mat @ xs[idx]
            if z_mask & (1 << idx):
                mat = mat @ zs[idx]
        hamiltonian += coeff * mat
    return (hamiltonian + hamiltonian.conj().T) / 2.0


def dense_alpha(n_qubits: int, h_terms: list[HamTerm], max_steps: int) -> tuple[bool, float | None, float | None, float | None, int, str]:
    hamiltonian = dense_hamiltonian_from_terms(n_qubits, h_terms)
    energies, eigenvectors = np.linalg.eigh(hamiltonian)
    _, _, zs = cached_site_ops(n_qubits)
    z_energy = eigenvectors.conj().T @ zs[0] @ eigenvectors
    coefficients = lanczos_coefficients(energies, z_energy, max_steps=max_steps)
    fit_valid, alpha, gamma, r2, _, _, status = fit_lanczos(coefficients)
    return fit_valid, alpha, gamma, r2, len(coefficients), status


def sparse_alpha(
    n_qubits: int,
    topology: str,
    seed: int,
    threshold: float,
    max_steps: int,
) -> SparseRow:
    h_terms = hamiltonian_terms(n_qubits, topology, seed)
    initial = {(0, 1): 1.0 + 0.0j}
    coefficients, max_terms, final_terms, hit_cap = sparse_lanczos(h_terms, initial, max_steps=max_steps, threshold=threshold)
    fit_valid, alpha, gamma, r2, _, _, status = fit_lanczos(coefficients)
    if hit_cap and not fit_valid:
        status = "active_pauli_support_cap_hit_before_valid_fit"
    elif hit_cap:
        status = f"{status}; active_pauli_support_cap_hit"
    return SparseRow(
        track="sparse",
        topology=topology,
        n_qubits=n_qubits,
        seed=seed,
        threshold=threshold,
        fit_valid=fit_valid,
        alpha=alpha if fit_valid else None,
        gamma=gamma if fit_valid else None,
        r_squared=r2,
        lanczos_count=len(coefficients),
        max_terms=max_terms,
        final_terms=final_terms,
        status=status,
    )


def equivalence_rows() -> tuple[list[dict], bool]:
    rows = []
    pass_all = True
    for topology in ["chain", "ring", "ladder"]:
        for seed in range(3):
            h_terms = hamiltonian_terms(8, topology, seed)
            dense_valid, dense_a, dense_g, dense_r2, dense_count, dense_status = dense_alpha(8, h_terms, max_steps=32)
            sparse = sparse_alpha(8, topology, seed, threshold=1e-15, max_steps=32)
            delta = (
                abs(float(dense_a) - float(sparse.alpha))
                if dense_a is not None and sparse.alpha is not None
                else None
            )
            passed = bool(dense_valid and sparse.fit_valid and delta is not None and delta <= 1e-5)
            pass_all = pass_all and passed
            rows.append(
                {
                    "topology": topology,
                    "seed": seed,
                    "dense_valid": dense_valid,
                    "dense_alpha": dense_a,
                    "dense_gamma": dense_g,
                    "dense_r2": dense_r2,
                    "dense_lanczos_count": dense_count,
                    "dense_status": dense_status,
                    "sparse_valid": sparse.fit_valid,
                    "sparse_alpha": sparse.alpha,
                    "sparse_gamma": sparse.gamma,
                    "sparse_r2": sparse.r_squared,
                    "sparse_lanczos_count": sparse.lanczos_count,
                    "sparse_max_terms": sparse.max_terms,
                    "alpha_delta": delta,
                    "passes": passed,
                }
            )
    return rows, pass_all


def tolerance_rows() -> list[dict]:
    rows = []
    for threshold in [1e-12, 1e-10, 1e-8]:
        sparse = sparse_alpha(8, "ladder", 0, threshold=threshold, max_steps=32)
        rows.append(
            {
                "threshold": threshold,
                "fit_valid": sparse.fit_valid,
                "alpha": sparse.alpha,
                "gamma": sparse.gamma,
                "r_squared": sparse.r_squared,
                "lanczos_count": sparse.lanczos_count,
                "max_terms": sparse.max_terms,
            }
        )
    return rows


def summarize_sparse(rows: list[SparseRow], n_qubits: int, topology: str) -> dict:
    subset = [row for row in rows if row.n_qubits == n_qubits and row.topology == topology]
    valid = [row for row in subset if row.fit_valid and row.alpha is not None]
    alpha_values = [float(row.alpha) for row in valid if row.alpha is not None]
    mean_alpha, std_alpha, sem_alpha = mean_std_sem(alpha_values)
    max_terms = max((row.max_terms for row in subset), default=0)
    return {
        "n_qubits": n_qubits,
        "topology": topology,
        "total": len(subset),
        "fit_valid_count": len(valid),
        "mean_alpha": mean_alpha,
        "std_alpha": std_alpha,
        "sem_alpha": sem_alpha,
        "max_terms_observed": max_terms,
    }


def scaling_rows(equivalence_passed: bool) -> list[SparseRow]:
    if not equivalence_passed:
        return []
    rows: list[SparseRow] = []
    for n_qubits, seeds, max_steps in [(10, 2, 28), (12, 1, 24)]:
        for topology in ["chain", "ring", "ladder"]:
            for seed in range(seeds):
                rows.append(sparse_alpha(n_qubits, topology, seed, threshold=1e-10, max_steps=max_steps))
    return rows


def order_for(summaries: list[dict], n_qubits: int) -> list[str]:
    rows = [row for row in summaries if row["n_qubits"] == n_qubits and row["mean_alpha"] is not None]
    return [row["topology"] for row in sorted(rows, key=lambda row: float(row["mean_alpha"]))]


def decide(equivalence_passed: bool, tolerance: list[dict], summaries: list[dict]) -> dict:
    if not equivalence_passed:
        return {
            "status": "matrix_free_equivalence_failed",
            "meaning": "Sparse Pauli Lanczos did not match the dense N=8 reference; no scaling claim is allowed.",
        }
    alphas = [row["alpha"] for row in tolerance if row["fit_valid"] and row["alpha"] is not None]
    tol_pass = len(alphas) == 3 and max(alphas) - min(alphas) <= 1e-6
    n10_order = order_for(summaries, 10)
    n12_order = order_for(summaries, 12)
    direction_pass = n10_order == ["chain", "ring", "ladder"] and n12_order == ["chain", "ring", "ladder"]
    if direction_pass and tol_pass:
        status = "matrix_free_n12_directional_feasibility_pass"
        meaning = "Sparse Pauli Lanczos matches dense N=8, is truncation-stable, and preserves chain < ring < ladder in a one-seed N=12 feasibility probe."
    elif direction_pass:
        status = "matrix_free_n12_directional_scaling_pass_tolerance_warning"
        meaning = "Ordering survives through N=12, but tolerance stability needs attention."
    else:
        status = "matrix_free_scaling_signal_not_validated"
        meaning = "Sparse method is available, but N=10/N=12 ordering does not preserve the certified direction."
    return {
        "status": status,
        "meaning": meaning,
        "tolerance_pass": bool(tol_pass),
        "n10_order": n10_order,
        "n12_order": n12_order,
    }


def write_svg(path: Path, summaries: list[dict]) -> None:
    width = 820
    height = 480
    margin = 70
    rows = [row for row in summaries if row["mean_alpha"] is not None]
    if not rows:
        path.write_text("<svg xmlns=\"http://www.w3.org/2000/svg\"/>", encoding="utf-8")
        return
    max_y = max(float(row["mean_alpha"]) for row in rows) + 0.08
    colors = {"chain": "#0f6bff", "ring": "#d95f02", "ladder": "#20844a"}
    parts = []
    groups = [10, 12]
    group_w = (width - 2 * margin) / len(groups)
    bar_w = 52
    by_key = {(row["n_qubits"], row["topology"]): row for row in rows}
    for gidx, n_qubits in enumerate(groups):
        gx = margin + gidx * group_w + group_w / 2
        for tidx, topology in enumerate(["chain", "ring", "ladder"]):
            row = by_key.get((n_qubits, topology))
            if row is None:
                continue
            alpha = float(row["mean_alpha"])
            x = gx + (tidx - 1) * (bar_w + 10)
            bar_h = (height - 2 * margin) * alpha / max_y
            y = height - margin - bar_h
            parts.append(f'<rect x="{x - bar_w/2:.2f}" y="{y:.2f}" width="{bar_w}" height="{bar_h:.2f}" fill="{colors[topology]}"/>')
            if row["sem_alpha"] is not None:
                err = (height - 2 * margin) * float(row["sem_alpha"]) / max_y
                parts.append(f'<line x1="{x:.2f}" y1="{y - err:.2f}" x2="{x:.2f}" y2="{y + err:.2f}" stroke="#222" stroke-width="1.5"/>')
        parts.append(f'<text x="{gx:.2f}" y="{height - 32}" text-anchor="middle" font-family="Arial" font-size="13">N={n_qubits}</text>')
    svg = f"""<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">
  <rect width="100%" height="100%" fill="white"/>
  <line x1="{margin}" y1="{height - margin}" x2="{width - margin}" y2="{height - margin}" stroke="#222"/>
  <line x1="{margin}" y1="{margin}" x2="{margin}" y2="{height - margin}" stroke="#222"/>
  {' '.join(parts)}
  <text x="{width / 2}" y="28" text-anchor="middle" font-family="Arial" font-size="18">Matrix-free Krylov alpha scaling</text>
  <text x="20" y="{height / 2}" text-anchor="middle" font-family="Arial" font-size="13" transform="rotate(-90 20 {height / 2})">mean alpha</text>
</svg>
"""
    path.write_text(svg, encoding="utf-8")


def main() -> None:
    equivalence, equivalence_passed = equivalence_rows()
    tolerance = tolerance_rows() if equivalence_passed else []
    sparse_rows = scaling_rows(equivalence_passed)
    summaries = [
        summarize_sparse(sparse_rows, n_qubits, topology)
        for n_qubits in [10, 12]
        for topology in ["chain", "ring", "ladder"]
    ]
    verdict = decide(equivalence_passed, tolerance, summaries)
    svg_path = Path(__file__).with_suffix(".svg")
    write_svg(svg_path, summaries)
    output = {
        "task": "Phase 9 matrix-free Liouvillian Lanczos",
        "scope": {
            "status": "matrix_free_scaling_gate",
            "precommitment": {
                "equivalence": "N=8 sparse alpha must match dense alpha to <= 1e-5 on 3 seeds per topology; this is a numerical equivalence gate, not a physics threshold",
                "truncation": "thresholds 1e-12, 1e-10, 1e-8 should give alpha stable to <= 1e-6 on ladder seed 0",
                "scaling": "chain < ring < ladder should survive at N=12 if scaling is valid",
            },
            "svg_plot": str(svg_path),
        },
        "equivalence": {
            "passed": bool(equivalence_passed),
            "rows": equivalence,
        },
        "tolerance": tolerance,
        "scaling_rows": [
            {
                "track": row.track,
                "topology": row.topology,
                "n_qubits": row.n_qubits,
                "seed": row.seed,
                "threshold": row.threshold,
                "fit_valid": row.fit_valid,
                "alpha": row.alpha,
                "gamma": row.gamma,
                "r_squared": row.r_squared,
                "lanczos_count": row.lanczos_count,
                "max_terms": row.max_terms,
                "final_terms": row.final_terms,
                "status": row.status,
            }
            for row in sparse_rows
        ],
        "summaries": summaries,
        "verdict": verdict,
    }
    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()
