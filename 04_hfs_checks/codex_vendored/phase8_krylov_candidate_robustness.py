"""Phase 8 Krylov candidate robustness checks.

This artifact stress-tests the Krylov topology candidate found in
phase8_krylov_complexity_topology_observable.py.  It keeps the same certified
Hamiltonian ensemble and asks whether the alpha ordering survives operator,
site, coupling-scale, and small-N changes.
"""

from __future__ import annotations

import json
import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from phase8_certified_regularized_otoc_rerun import (
    certify,
    edges_for_topology,
    reference_sff,
    site_ops,
    spacing_ratios,
)
from phase8_krylov_complexity_topology_observable import fit_lanczos, lanczos_coefficients


@dataclass(frozen=True)
class RobustRow:
    variant: str
    topology: str
    seed: int
    n_qubits: int
    certified: bool
    gate_reason: str
    fit_valid: bool
    alpha: float | None
    gamma: float | None
    r_squared: float | None
    lanczos_count: int
    status: str


@dataclass(frozen=True)
class RobustSummary:
    variant: str
    topology: str
    total: int
    certified_count: int
    fit_valid_count: int
    mean_alpha: float | None
    std_alpha: float | None
    sem_alpha: float | None
    mean_gamma: float | None
    mean_r_squared: float | None


SITE_OP_CACHE: dict[int, tuple[list[np.ndarray], list[np.ndarray], list[np.ndarray]]] = {}
H_STATIC_CACHE: dict[tuple[int, str], tuple[np.ndarray, list[np.ndarray]]] = {}


def cached_site_ops(n_qubits: int) -> tuple[list[np.ndarray], list[np.ndarray], list[np.ndarray]]:
    if n_qubits not in SITE_OP_CACHE:
        SITE_OP_CACHE[n_qubits] = site_ops(n_qubits)
    return SITE_OP_CACHE[n_qubits]


def cached_hamiltonian_static(n_qubits: int, topology: str) -> tuple[np.ndarray, list[np.ndarray]]:
    key = (n_qubits, topology)
    if key not in H_STATIC_CACHE:
        xs, _, zs = cached_site_ops(n_qubits)
        dim = 2**n_qubits
        static = np.zeros((dim, dim), dtype=complex)
        for i, j in edges_for_topology(topology, n_qubits):
            static += -1.0 * (zs[i] @ zs[j])
        for idx in range(n_qubits):
            static += -0.9 * xs[idx] - 0.7 * zs[idx]
        H_STATIC_CACHE[key] = ((static + static.conj().T) / 2.0, zs)
    return H_STATIC_CACHE[key]


def build_cached_symmetry_broken_hamiltonian(
    n_qubits: int,
    topology: str,
    rng: np.random.Generator,
) -> np.ndarray:
    static, zs = cached_hamiltonian_static(n_qubits, topology)
    hamiltonian = static.copy()
    random_z = 0.19 * rng.normal(size=n_qubits)
    for idx, shift in enumerate(random_z):
        hamiltonian += -float(shift) * zs[idx]
    return (hamiltonian + hamiltonian.conj().T) / 2.0


def mean_std_sem(values: list[float]) -> tuple[float | None, float | None, float | None]:
    if not values:
        return None, None, None
    if len(values) == 1:
        return float(values[0]), 0.0, 0.0
    std = float(np.std(values, ddof=1))
    return float(np.mean(values)), std, float(std / math.sqrt(len(values)))


def operator_in_energy_basis(
    operator_name: str,
    site: int,
    n_qubits: int,
    basis: np.ndarray,
    eigenvectors: np.ndarray,
) -> np.ndarray:
    xs, _, zs = cached_site_ops(n_qubits)
    if operator_name == "Z":
        op_full = zs[site]
    elif operator_name == "X":
        op_full = xs[site]
    else:
        raise ValueError(f"unknown operator {operator_name}")
    op_sector = basis.conj().T @ op_full @ basis
    return eigenvectors.conj().T @ op_sector @ eigenvectors


def fit_operator(
    variant: str,
    topology: str,
    seed: int,
    n_qubits: int,
    energies: np.ndarray,
    op_energy: np.ndarray,
    energy_scale: float,
    max_steps: int,
) -> RobustRow:
    coefficients = lanczos_coefficients(energy_scale * energies, op_energy, max_steps=max_steps)
    fit_valid, alpha, gamma, r2, _, _, status = fit_lanczos(coefficients)
    return RobustRow(
        variant=variant,
        topology=topology,
        seed=seed,
        n_qubits=n_qubits,
        certified=True,
        gate_reason="certified",
        fit_valid=fit_valid,
        alpha=alpha if fit_valid else None,
        gamma=gamma if fit_valid else None,
        r_squared=r2,
        lanczos_count=len(coefficients),
        status=status,
    )


def gate_failed_row(
    variant: str,
    topology: str,
    seed: int,
    n_qubits: int,
    reason: str,
) -> RobustRow:
    return RobustRow(
        variant=variant,
        topology=topology,
        seed=seed,
        n_qubits=n_qubits,
        certified=False,
        gate_reason=reason,
        fit_valid=False,
        alpha=None,
        gamma=None,
        r_squared=None,
        lanczos_count=0,
        status="not_extractable_gate_failed",
    )


def evaluate_n8_seed(
    topology: str,
    seed: int,
    sff_times: np.ndarray,
    goe_ref: np.ndarray,
    poisson_ref: np.ndarray,
) -> list[RobustRow]:
    n_qubits = 8
    rng = np.random.default_rng(20260509 + 1000 * seed + 37 * len(topology))
    hamiltonian = build_cached_symmetry_broken_hamiltonian(n_qubits, topology, rng)
    certificate = certify(hamiltonian, topology, n_qubits, [], sff_times, goe_ref, poisson_ref)
    variants = [
        ("baseline_Z0", "Z", 0, 1.0),
        ("operator_X0", "X", 0, 1.0),
        ("interior_Z3", "Z", 3, 1.0),
        ("scale_half_Z0", "Z", 0, 0.5),
        ("scale_two_Z0", "Z", 0, 2.0),
    ]
    if not certificate.passed or certificate.basis is None:
        return [gate_failed_row(name, topology, seed, n_qubits, certificate.reason) for name, _, _, _ in variants]

    basis = certificate.basis
    h_sector = basis.conj().T @ hamiltonian @ basis
    energies, eigenvectors = np.linalg.eigh((h_sector + h_sector.conj().T) / 2.0)
    op_cache: dict[tuple[str, int], np.ndarray] = {}
    rows = []
    for name, op_name, site, scale in variants:
        key = (op_name, site)
        if key not in op_cache:
            op_cache[key] = operator_in_energy_basis(op_name, site, n_qubits, basis, eigenvectors)
        rows.append(fit_operator(name, topology, seed, n_qubits, energies, op_cache[key], scale, max_steps=48))
    return rows


def evaluate_n10_seed(
    topology: str,
    seed: int,
) -> RobustRow:
    n_qubits = 10
    rng = np.random.default_rng(20260510 + 1000 * seed + 41 * len(topology))
    hamiltonian = build_cached_symmetry_broken_hamiltonian(n_qubits, topology, rng)
    energies, eigenvectors = np.linalg.eigh((hamiltonian + hamiltonian.conj().T) / 2.0)
    ratios = spacing_ratios(energies)
    mean_r = float(np.mean(ratios)) if ratios else None
    if mean_r is None or not (0.50 <= mean_r <= 0.58):
        return gate_failed_row("n10_spot_Z0", topology, seed, n_qubits, "n10_spot_spacing_not_in_goe_band")

    identity_basis = np.eye(2**n_qubits, dtype=complex)
    op_energy = operator_in_energy_basis("Z", 0, n_qubits, identity_basis, eigenvectors)
    return fit_operator("n10_spot_Z0", topology, seed, n_qubits, energies, op_energy, 1.0, max_steps=40)


def summarize(rows: list[RobustRow], variant: str, topology: str) -> RobustSummary:
    subset = [row for row in rows if row.variant == variant and row.topology == topology]
    certified = [row for row in subset if row.certified]
    valid = [row for row in subset if row.fit_valid and row.alpha is not None]
    alpha_values = [float(row.alpha) for row in valid if row.alpha is not None]
    gamma_values = [float(row.gamma) for row in valid if row.gamma is not None]
    r2_values = [float(row.r_squared) for row in valid if row.r_squared is not None]
    mean_alpha, std_alpha, sem_alpha = mean_std_sem(alpha_values)
    mean_gamma, _, _ = mean_std_sem(gamma_values)
    mean_r2, _, _ = mean_std_sem(r2_values)
    return RobustSummary(
        variant=variant,
        topology=topology,
        total=len(subset),
        certified_count=len(certified),
        fit_valid_count=len(valid),
        mean_alpha=mean_alpha,
        std_alpha=std_alpha,
        sem_alpha=sem_alpha,
        mean_gamma=mean_gamma,
        mean_r_squared=mean_r2,
    )


def topology_test(summaries: list[RobustSummary], variant: str, *, min_rows: int, require_3se: bool) -> dict:
    expected = ["chain", "ring", "ladder"]
    subset = {row.topology: row for row in summaries if row.variant == variant}
    observed_rows = [subset[name] for name in expected if name in subset and subset[name].mean_alpha is not None]
    observed_order = [row.topology for row in sorted(observed_rows, key=lambda row: float(row.mean_alpha))]
    enough_rows = all(name in subset and subset[name].fit_valid_count >= min_rows for name in expected)
    adjacent = []
    for left_name, right_name in zip(expected, expected[1:]):
        left = subset.get(left_name)
        right = subset.get(right_name)
        if (
            left is None
            or right is None
            or left.mean_alpha is None
            or right.mean_alpha is None
            or left.sem_alpha is None
            or right.sem_alpha is None
        ):
            adjacent.append({"pair": f"{left_name}_vs_{right_name}", "passes": False, "reason": "insufficient_alpha"})
            continue
        difference = float(right.mean_alpha - left.mean_alpha)
        threshold = float(3.0 * math.sqrt(left.sem_alpha**2 + right.sem_alpha**2))
        adjacent.append(
            {
                "pair": f"{left_name}_vs_{right_name}",
                "difference": difference,
                "threshold_3se": threshold,
                "passes": bool(difference >= threshold),
            }
        )
    order_pass = observed_order == expected
    significance_pass = all(item.get("passes", False) for item in adjacent) if require_3se else order_pass
    return {
        "variant": variant,
        "predicted_order": expected,
        "observed_order": observed_order,
        "enough_rows": bool(enough_rows),
        "require_3se": bool(require_3se),
        "adjacent_tests": adjacent,
        "passes": bool(enough_rows and order_pass and significance_pass),
    }


def scale_tests(summaries: list[RobustSummary]) -> list[dict]:
    out = []
    by_key = {(row.variant, row.topology): row for row in summaries}
    for topology in ["chain", "ring", "ladder"]:
        base = by_key.get(("baseline_Z0", topology))
        half = by_key.get(("scale_half_Z0", topology))
        two = by_key.get(("scale_two_Z0", topology))
        half_ratio = (
            float(half.mean_alpha / base.mean_alpha)
            if base and half and base.mean_alpha is not None and half.mean_alpha is not None
            else None
        )
        two_ratio = (
            float(two.mean_alpha / base.mean_alpha)
            if base and two and base.mean_alpha is not None and two.mean_alpha is not None
            else None
        )
        out.append(
            {
                "topology": topology,
                "half_ratio": half_ratio,
                "two_ratio": two_ratio,
                "half_passes": bool(half_ratio is not None and 0.45 <= half_ratio <= 0.55),
                "two_passes": bool(two_ratio is not None and 1.90 <= two_ratio <= 2.10),
            }
        )
    return out


def decide(summaries: list[RobustSummary]) -> dict:
    tests = [
        topology_test(summaries, "baseline_Z0", min_rows=10, require_3se=True),
        topology_test(summaries, "operator_X0", min_rows=10, require_3se=True),
        topology_test(summaries, "interior_Z3", min_rows=10, require_3se=True),
        topology_test(summaries, "n10_spot_Z0", min_rows=1, require_3se=False),
    ]
    scale = scale_tests(summaries)
    core_pass = all(test["passes"] for test in tests[:3]) and all(
        row["half_passes"] and row["two_passes"] for row in scale
    )
    n10_pass = tests[3]["passes"]
    if core_pass and n10_pass:
        status = "krylov_candidate_robustness_pass"
        meaning = "The topology-ordered alpha candidate survives operator, site, scale, and small-N spot checks."
    elif core_pass:
        status = "krylov_candidate_core_robust_n10_inconclusive"
        meaning = "The N=8 robustness checks pass, but the N=10 spot check is too sparse or does not preserve the order."
    else:
        status = "krylov_candidate_robustness_failed"
        meaning = "At least one pre-committed core robustness falsifier failed."
    return {
        "status": status,
        "meaning": meaning,
        "topology_tests": tests,
        "scale_tests": scale,
    }


def row_dict(row: RobustRow) -> dict:
    return {
        "variant": row.variant,
        "topology": row.topology,
        "seed": row.seed,
        "n_qubits": row.n_qubits,
        "certified": bool(row.certified),
        "gate_reason": row.gate_reason,
        "fit_valid": bool(row.fit_valid),
        "alpha": row.alpha,
        "gamma": row.gamma,
        "r_squared": row.r_squared,
        "lanczos_count": row.lanczos_count,
        "status": row.status,
    }


def summary_dict(row: RobustSummary) -> dict:
    return {
        "variant": row.variant,
        "topology": row.topology,
        "total": row.total,
        "certified_count": row.certified_count,
        "fit_valid_count": row.fit_valid_count,
        "mean_alpha": row.mean_alpha,
        "std_alpha": row.std_alpha,
        "sem_alpha": row.sem_alpha,
        "mean_gamma": row.mean_gamma,
        "mean_r_squared": row.mean_r_squared,
    }


def write_svg(path: Path, summaries: list[RobustSummary]) -> None:
    variants = ["baseline_Z0", "operator_X0", "interior_Z3", "n10_spot_Z0"]
    topologies = ["chain", "ring", "ladder"]
    by_key = {(row.variant, row.topology): row for row in summaries}
    width = 940
    height = 500
    margin = 70
    plot_w = width - 2 * margin
    plot_h = height - 2 * margin
    values = [row.mean_alpha for row in summaries if row.mean_alpha is not None and row.variant in variants]
    if not values:
        path.write_text("<svg xmlns=\"http://www.w3.org/2000/svg\"/>", encoding="utf-8")
        return
    max_y = max(float(max(values)), 0.1)
    colors = {"chain": "#0f6bff", "ring": "#d95f02", "ladder": "#20844a"}
    parts = []
    group_w = plot_w / len(variants)
    bar_w = 42
    for vidx, variant in enumerate(variants):
        group_x = margin + vidx * group_w + group_w / 2
        for tidx, topology in enumerate(topologies):
            row = by_key.get((variant, topology))
            if row is None or row.mean_alpha is None:
                continue
            x = group_x + (tidx - 1) * (bar_w + 8)
            bar_h = plot_h * float(row.mean_alpha) / max_y
            y = height - margin - bar_h
            parts.append(f'<rect x="{x - bar_w/2:.2f}" y="{y:.2f}" width="{bar_w}" height="{bar_h:.2f}" fill="{colors[topology]}"/>')
            if row.sem_alpha is not None:
                err = plot_h * float(row.sem_alpha) / max_y
                parts.append(f'<line x1="{x:.2f}" y1="{y - err:.2f}" x2="{x:.2f}" y2="{y + err:.2f}" stroke="#222" stroke-width="1.5"/>')
        parts.append(f'<text x="{group_x:.2f}" y="{height - 30}" text-anchor="middle" font-family="Arial" font-size="11">{variant}</text>')
    legend = []
    for idx, topology in enumerate(topologies):
        lx = width - margin - 160 + idx * 62
        legend.append(f'<rect x="{lx}" y="42" width="14" height="14" fill="{colors[topology]}"/>')
        legend.append(f'<text x="{lx + 18}" y="54" font-family="Arial" font-size="12">{topology}</text>')
    svg = f"""<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">
  <rect width="100%" height="100%" fill="white"/>
  <line x1="{margin}" y1="{height - margin}" x2="{width - margin}" y2="{height - margin}" stroke="#222"/>
  <line x1="{margin}" y1="{margin}" x2="{margin}" y2="{height - margin}" stroke="#222"/>
  {' '.join(parts)}
  {' '.join(legend)}
  <text x="{width / 2}" y="28" text-anchor="middle" font-family="Arial" font-size="18">Krylov alpha robustness checks</text>
  <text x="20" y="{height / 2}" text-anchor="middle" font-family="Arial" font-size="13" transform="rotate(-90 20 {height / 2})">mean alpha</text>
</svg>
"""
    path.write_text(svg, encoding="utf-8")


def main() -> None:
    topologies = ["chain", "ring", "ladder"]
    sff_times_8 = np.linspace(0.0, 60.0, 121)
    rng8 = np.random.default_rng(20260509)
    goe8, poisson8 = reference_sff(2**8, sff_times_8, rng8, samples=10)
    rows: list[RobustRow] = []
    for topology in topologies:
        for seed in range(18):
            rows.extend(evaluate_n8_seed(topology, seed, sff_times_8, goe8, poisson8))

    for topology in topologies:
        for seed in range(1):
            rows.append(evaluate_n10_seed(topology, seed))

    variants = ["baseline_Z0", "operator_X0", "interior_Z3", "scale_half_Z0", "scale_two_Z0", "n10_spot_Z0"]
    summaries = [summarize(rows, variant, topology) for variant in variants for topology in topologies]
    verdict = decide(summaries)
    svg_path = Path(__file__).with_suffix(".svg")
    write_svg(svg_path, summaries)
    output = {
        "task": "Phase 8 Krylov candidate robustness",
        "scope": {
            "status": "robustness_falsifier_for_krylov_topology_candidate",
            "precommitment": {
                "core_variants": ["baseline_Z0", "operator_X0", "interior_Z3"],
                "predicted_order": "chain < ring < ladder",
                "core_claim_rule": "each core variant must clear adjacent 3-SE thresholds with at least 10 fit-valid rows per topology",
                "scale_rule": "scale_half alpha/base alpha in [0.45,0.55] and scale_two alpha/base alpha in [1.90,2.10]",
                "n10_rule": "small spot check only; uses spacing-ratio certification and requires at least 1 fit-valid row per topology with order chain < ring < ladder",
            },
            "svg_plot": str(svg_path),
        },
        "parameters": {
            "n8_seeds_per_topology": 18,
            "n10_seeds_per_topology": 1,
            "topologies": topologies,
            "hamiltonian_kind": "symmetry_broken_mixed_field",
            "liouvillian": "L(O)=i[H,O]",
            "inner_product": "Tr(A^dagger B)/D",
        },
        "summaries": [summary_dict(row) for row in summaries],
        "rows": [row_dict(row) for row in rows],
        "verdict": verdict,
    }
    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()
