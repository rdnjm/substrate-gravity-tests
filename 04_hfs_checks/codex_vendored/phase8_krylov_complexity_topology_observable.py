"""Phase 8 Krylov-complexity topology observable.

This artifact tests topology-dependent operator growth through Lanczos
coefficients in operator space.  The matching .md records the pre-commitment
before execution.
"""

from __future__ import annotations

import json
import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from phase8_certified_regularized_otoc_rerun import build_hamiltonian, certify, reference_sff, site_ops


@dataclass(frozen=True)
class KrylovRow:
    topology: str
    seed: int
    certified: bool
    gate_reason: str
    fit_valid: bool
    alpha: float | None
    gamma: float | None
    r_squared: float | None
    lanczos_count: int
    fit_start: int | None
    fit_end: int | None
    status: str
    coefficients: list[float]


@dataclass(frozen=True)
class KrylovSummary:
    topology: str
    total: int
    certified_count: int
    fit_valid_count: int
    certification_rate: float
    fit_rate_total: float
    fit_rate_certified: float
    mean_alpha: float | None
    std_alpha: float | None
    sem_alpha: float | None
    mean_gamma: float | None
    sem_gamma: float | None
    mean_r_squared: float | None
    mean_lanczos_count: float | None


def hs_norm(operator: np.ndarray) -> float:
    dim = operator.shape[0]
    return float(np.sqrt(np.vdot(operator, operator).real / dim))


def hs_inner(left: np.ndarray, right: np.ndarray) -> complex:
    dim = left.shape[0]
    return np.vdot(left, right) / dim


def liouvillian_action(operator: np.ndarray, energies: np.ndarray) -> np.ndarray:
    return 1j * (energies[:, None] - energies[None, :]) * operator


def lanczos_coefficients(
    energies: np.ndarray,
    initial_operator: np.ndarray,
    *,
    max_steps: int = 48,
    tol: float = 1e-11,
) -> list[float]:
    norm = hs_norm(initial_operator)
    if norm <= tol:
        return []
    q = initial_operator / norm
    q_prev = np.zeros_like(q)
    basis: list[np.ndarray] = [q.copy()]
    b_prev = 0.0
    coefficients: list[float] = []

    for _ in range(max_steps):
        work = liouvillian_action(q, energies) - b_prev * q_prev
        # Full re-orthogonalization keeps the finite-D operator Krylov chain
        # stable enough for topology comparisons.
        for vec in basis:
            work = work - hs_inner(vec, work) * vec
        b_next = hs_norm(work)
        if not np.isfinite(b_next) or b_next <= tol:
            break
        coefficients.append(float(b_next))
        q_prev = q
        q = work / b_next
        basis.append(q.copy())
        b_prev = b_next
    return coefficients


def fit_lanczos(coefficients: list[float]) -> tuple[bool, float | None, float | None, float | None, int | None, int | None, str]:
    if len(coefficients) < 12:
        return False, None, None, None, None, None, "too_few_lanczos_coefficients"
    start = 4
    end = min(24, len(coefficients) - 4)
    if end - start < 8:
        return False, None, None, None, start, end, "fixed_window_too_short"
    n_values = np.arange(1, len(coefficients) + 1, dtype=float)
    x = n_values[start:end]
    y = np.array(coefficients[start:end], dtype=float)
    design = np.vstack([x, np.ones_like(x)]).T
    alpha, gamma = np.linalg.lstsq(design, y, rcond=None)[0]
    predicted = alpha * x + gamma
    ss_res = float(np.sum((y - predicted) ** 2))
    ss_tot = float(np.sum((y - np.mean(y)) ** 2))
    r_squared = 1.0 - ss_res / ss_tot if ss_tot > 0 else 0.0
    if r_squared < 0.90:
        return False, None, None, r_squared, start, end, "linear_fit_r2_below_threshold"
    if not (0.05 <= float(alpha) <= 10.0):
        return False, float(alpha), float(gamma), r_squared, start, end, "alpha_outside_order_one_sanity_band"
    return True, float(alpha), float(gamma), r_squared, start, end, "alpha_fit_reported"


def evaluate_seed(
    topology: str,
    seed: int,
    n_qubits: int,
    sff_times: np.ndarray,
    goe_ref: np.ndarray,
    poisson_ref: np.ndarray,
) -> KrylovRow:
    rng = np.random.default_rng(20260508 + 1000 * seed + 31 * len(topology))
    hamiltonian = build_hamiltonian(n_qubits, topology, "symmetry_broken_mixed_field", rng)
    certificate = certify(hamiltonian, topology, n_qubits, [], sff_times, goe_ref, poisson_ref)
    if not certificate.passed or certificate.basis is None:
        return KrylovRow(
            topology=topology,
            seed=seed,
            certified=False,
            gate_reason=certificate.reason,
            fit_valid=False,
            alpha=None,
            gamma=None,
            r_squared=None,
            lanczos_count=0,
            fit_start=None,
            fit_end=None,
            status="not_extractable_gate_failed",
            coefficients=[],
        )

    _, _, zs = site_ops(n_qubits)
    basis = certificate.basis
    h_sector = basis.conj().T @ hamiltonian @ basis
    energies, eigenvectors = np.linalg.eigh((h_sector + h_sector.conj().T) / 2.0)
    z_sector = basis.conj().T @ zs[0] @ basis
    z_energy = eigenvectors.conj().T @ z_sector @ eigenvectors
    coefficients = lanczos_coefficients(energies, z_energy, max_steps=48)
    fit_valid, alpha, gamma, r2, fit_start, fit_end, status = fit_lanczos(coefficients)
    return KrylovRow(
        topology=topology,
        seed=seed,
        certified=True,
        gate_reason=certificate.reason,
        fit_valid=fit_valid,
        alpha=alpha if fit_valid else None,
        gamma=gamma if fit_valid else None,
        r_squared=r2,
        lanczos_count=len(coefficients),
        fit_start=fit_start,
        fit_end=fit_end,
        status=status,
        coefficients=coefficients,
    )


def mean_std_sem(values: list[float]) -> tuple[float | None, float | None, float | None]:
    if not values:
        return None, None, None
    if len(values) == 1:
        return float(values[0]), 0.0, 0.0
    std = float(np.std(values, ddof=1))
    return float(np.mean(values)), std, float(std / math.sqrt(len(values)))


def summarize(topology: str, rows: list[KrylovRow]) -> KrylovSummary:
    certified = [row for row in rows if row.certified]
    valid = [row for row in rows if row.fit_valid and row.alpha is not None]
    alpha_values = [float(row.alpha) for row in valid if row.alpha is not None]
    gamma_values = [float(row.gamma) for row in valid if row.gamma is not None]
    r2_values = [float(row.r_squared) for row in valid if row.r_squared is not None]
    counts = [float(row.lanczos_count) for row in certified]
    mean_alpha, std_alpha, sem_alpha = mean_std_sem(alpha_values)
    mean_gamma, _, sem_gamma = mean_std_sem(gamma_values)
    mean_r2, _, _ = mean_std_sem(r2_values)
    mean_count, _, _ = mean_std_sem(counts)
    return KrylovSummary(
        topology=topology,
        total=len(rows),
        certified_count=len(certified),
        fit_valid_count=len(valid),
        certification_rate=len(certified) / len(rows) if rows else 0.0,
        fit_rate_total=len(valid) / len(rows) if rows else 0.0,
        fit_rate_certified=len(valid) / len(certified) if certified else 0.0,
        mean_alpha=mean_alpha,
        std_alpha=std_alpha,
        sem_alpha=sem_alpha,
        mean_gamma=mean_gamma,
        sem_gamma=sem_gamma,
        mean_r_squared=mean_r2,
        mean_lanczos_count=mean_count,
    )


def adjacent_tests(summaries: list[KrylovSummary]) -> list[dict]:
    expected = ["chain", "ring", "ladder"]
    by_topology = {row.topology: row for row in summaries}
    tests = []
    for left_name, right_name in zip(expected, expected[1:]):
        left = by_topology[left_name]
        right = by_topology[right_name]
        if left.mean_alpha is None or right.mean_alpha is None or left.sem_alpha is None or right.sem_alpha is None:
            tests.append({"pair": f"{left_name}_vs_{right_name}", "status": "insufficient_alpha", "passes": False})
            continue
        difference = float(right.mean_alpha - left.mean_alpha)
        threshold = float(3.0 * math.sqrt(left.sem_alpha**2 + right.sem_alpha**2))
        tests.append(
            {
                "pair": f"{left_name}_vs_{right_name}",
                "expected_order": f"{left_name} < {right_name}",
                "difference": difference,
                "threshold_3se": threshold,
                "passes": bool(difference >= threshold),
            }
        )
    return tests


def decide(summaries: list[KrylovSummary]) -> dict:
    expected_order = ["chain", "ring", "ladder"]
    order_rows = [row for row in summaries if row.mean_alpha is not None]
    observed_order = [row.topology for row in sorted(order_rows, key=lambda row: float(row.mean_alpha))]
    tests = adjacent_tests(summaries)
    enough_rows = all(row.fit_valid_count >= 10 for row in summaries)
    sanity = all(row.mean_alpha is not None and 0.05 <= row.mean_alpha <= 10.0 for row in summaries)

    gamma_rows = [row for row in summaries if row.mean_gamma is not None]
    gamma_order = [row.topology for row in sorted(gamma_rows, key=lambda row: float(row.mean_gamma))]

    if len(observed_order) < 3 or not enough_rows:
        status = "too_sparse_for_krylov_topology_claim"
        meaning = "At least one topology lacks enough fit-valid alpha rows."
    elif observed_order != expected_order:
        if all(test.get("passes", False) or test.get("difference", 0.0) < 0 for test in tests):
            status = "unexpected_krylov_ordering_finding_not_signature"
        else:
            status = "krylov_topology_signature_retired_wrong_ordering"
        meaning = "The observed alpha ordering does not match the pre-committed topology prediction."
    elif not all(test.get("passes", False) for test in tests):
        status = "krylov_topology_signature_not_significant"
        meaning = "The predicted alpha ordering appears but does not clear the 3-SE threshold."
    elif not sanity:
        status = "krylov_diagnostic_failure_alpha_not_order_one"
        meaning = "Alpha values are outside the pre-committed order-one sanity band."
    else:
        status = "krylov_topology_signature_candidate"
        meaning = "Alpha ordering matches the pre-commitment and clears adjacent 3-SE thresholds."

    return {
        "status": status,
        "meaning": meaning,
        "predicted_alpha_order": expected_order,
        "observed_alpha_order": observed_order,
        "alpha_tests": tests,
        "gamma_order_diagnostic": gamma_order,
    }


def row_dict(row: KrylovRow) -> dict:
    return {
        "topology": row.topology,
        "seed": row.seed,
        "certified": bool(row.certified),
        "gate_reason": row.gate_reason,
        "fit_valid": bool(row.fit_valid),
        "alpha": row.alpha,
        "gamma": row.gamma,
        "r_squared": row.r_squared,
        "lanczos_count": row.lanczos_count,
        "fit_start": row.fit_start,
        "fit_end": row.fit_end,
        "status": row.status,
        "coefficients": row.coefficients,
    }


def summary_dict(row: KrylovSummary) -> dict:
    return {
        "topology": row.topology,
        "total": row.total,
        "certified_count": row.certified_count,
        "fit_valid_count": row.fit_valid_count,
        "certification_rate": row.certification_rate,
        "fit_rate_total": row.fit_rate_total,
        "fit_rate_certified": row.fit_rate_certified,
        "mean_alpha": row.mean_alpha,
        "std_alpha": row.std_alpha,
        "sem_alpha": row.sem_alpha,
        "mean_gamma": row.mean_gamma,
        "sem_gamma": row.sem_gamma,
        "mean_r_squared": row.mean_r_squared,
        "mean_lanczos_count": row.mean_lanczos_count,
    }


def write_svg(path: Path, summaries: list[KrylovSummary]) -> None:
    width = 760
    height = 420
    margin = 66
    values = [row for row in summaries if row.mean_alpha is not None]
    if not values:
        path.write_text("<svg xmlns=\"http://www.w3.org/2000/svg\"/>", encoding="utf-8")
        return
    max_y = max(float(row.mean_alpha + (row.sem_alpha or 0.0)) for row in values)
    max_y = max(max_y, 0.1)
    colors = {"chain": "#0f6bff", "ring": "#d95f02", "ladder": "#20844a"}
    parts = []
    bar_width = 84
    for idx, row in enumerate(values):
        x = margin + idx * ((width - 2 * margin) / max(1, len(values) - 1))
        bar_h = (height - 2 * margin) * float(row.mean_alpha) / max_y
        y = height - margin - bar_h
        color = colors.get(row.topology, "#555")
        parts.append(f'<rect x="{x - bar_width / 2:.2f}" y="{y:.2f}" width="{bar_width}" height="{bar_h:.2f}" fill="{color}"/>')
        if row.sem_alpha is not None:
            err = (height - 2 * margin) * float(row.sem_alpha) / max_y
            parts.append(f'<line x1="{x:.2f}" y1="{y - err:.2f}" x2="{x:.2f}" y2="{y + err:.2f}" stroke="#222" stroke-width="2"/>')
            parts.append(f'<line x1="{x - 12:.2f}" y1="{y - err:.2f}" x2="{x + 12:.2f}" y2="{y - err:.2f}" stroke="#222" stroke-width="2"/>')
            parts.append(f'<line x1="{x - 12:.2f}" y1="{y + err:.2f}" x2="{x + 12:.2f}" y2="{y + err:.2f}" stroke="#222" stroke-width="2"/>')
        parts.append(f'<text x="{x:.2f}" y="{height - 30}" text-anchor="middle" font-family="Arial" font-size="13">{row.topology}</text>')
    svg = f"""<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">
  <rect width="100%" height="100%" fill="white"/>
  <line x1="{margin}" y1="{height - margin}" x2="{width - margin}" y2="{height - margin}" stroke="#222"/>
  <line x1="{margin}" y1="{margin}" x2="{margin}" y2="{height - margin}" stroke="#222"/>
  {' '.join(parts)}
  <text x="{width / 2}" y="28" text-anchor="middle" font-family="Arial" font-size="18">Krylov alpha by topology</text>
  <text x="18" y="{height / 2}" text-anchor="middle" font-family="Arial" font-size="13" transform="rotate(-90 18 {height / 2})">mean alpha</text>
</svg>
"""
    path.write_text(svg, encoding="utf-8")


def main() -> None:
    n_qubits = 8
    seeds_per_topology = 30
    topologies = ["chain", "ring", "ladder"]
    sff_times = np.linspace(0.0, 60.0, 121)
    rng = np.random.default_rng(20260508)
    goe_ref, poisson_ref = reference_sff(2**n_qubits, sff_times, rng, samples=10)
    rows = [
        evaluate_seed(topology, seed, n_qubits, sff_times, goe_ref, poisson_ref)
        for topology in topologies
        for seed in range(seeds_per_topology)
    ]
    summaries = [summarize(topology, [row for row in rows if row.topology == topology]) for topology in topologies]
    verdict = decide(summaries)
    svg_path = Path(__file__).with_suffix(".svg")
    write_svg(svg_path, summaries)
    output = {
        "task": "Phase 8 Krylov complexity topology observable",
        "scope": {
            "status": "krylov_topology_observable_not_physical_signature_until_decision_rule_passes",
            "precommitment": {
                "predicted_alpha_order": "chain < ring < ladder",
                "alpha_sanity_band": "0.05 <= alpha <= 10",
                "predicted_gamma_order_diagnostic": "chain <= ring <= ladder",
                "fit_window": "n = 4 ... min(24, len(b)-4)",
                "fit_threshold": "R2 >= 0.90",
                "pivot_if_no_signature": "larger_N_sparse_methods_preferably_SFF",
            },
            "svg_plot": str(svg_path),
        },
        "parameters": {
            "n_qubits": n_qubits,
            "seeds_per_topology": seeds_per_topology,
            "topologies": topologies,
            "initial_operator": "Z_0",
            "liouvillian": "L(O)=i[H,O]",
            "lanczos_max_steps": 48,
            "inner_product": "Tr(A^dagger B)/D",
        },
        "summaries": [summary_dict(row) for row in summaries],
        "rows": [row_dict(row) for row in rows],
        "verdict": verdict,
    }
    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()

