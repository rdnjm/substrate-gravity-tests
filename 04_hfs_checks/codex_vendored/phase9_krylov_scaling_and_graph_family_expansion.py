"""Phase 9 Krylov scaling and graph-family expansion.

This artifact tests whether the certified N=8 Krylov topology signature
survives small scaling and graph-family variation.  It deliberately does not
pretend that the current dense energy-basis method reaches N=12; it records the
N=12 method boundary explicitly.
"""

from __future__ import annotations

import json
import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from phase8_certified_regularized_otoc_rerun import certify, reference_sff, spacing_ratios
from phase8_krylov_candidate_robustness import cached_site_ops, mean_std_sem, operator_in_energy_basis
from phase8_krylov_complexity_topology_observable import fit_lanczos, lanczos_coefficients


@dataclass(frozen=True)
class GraphSpec:
    name: str
    n_qubits: int
    edges: tuple[tuple[int, int], ...]
    family: str
    role: str


@dataclass(frozen=True)
class Phase9Row:
    track: str
    graph: str
    seed: int
    n_qubits: int
    mean_degree: float
    laplacian_gap: float
    certified: bool
    gate_reason: str
    fit_valid: bool
    alpha: float | None
    gamma: float | None
    r_squared: float | None
    lanczos_count: int
    status: str


def graph_specs() -> list[GraphSpec]:
    chain8 = tuple((idx, idx + 1) for idx in range(7))
    ring8 = tuple((idx, (idx + 1) % 8) for idx in range(8))
    ladder8 = tuple(
        list((idx, idx + 1) for idx in range(3))
        + list((4 + idx, 5 + idx) for idx in range(3))
        + list((idx, 4 + idx) for idx in range(4))
    )
    square3x3 = []
    for r in range(3):
        for c in range(3):
            node = 3 * r + c
            if c < 2:
                square3x3.append((node, node + 1))
            if r < 2:
                square3x3.append((node, node + 3))
    cube8 = []
    for node in range(8):
        for bit in range(3):
            other = node ^ (1 << bit)
            if node < other:
                cube8.append((node, other))
    star8 = tuple((0, idx) for idx in range(1, 8))
    return [
        GraphSpec("chain8", 8, chain8, "chain", "certified_baseline"),
        GraphSpec("ring8", 8, ring8, "ring", "certified_baseline"),
        GraphSpec("ladder8", 8, ladder8, "ladder", "certified_baseline"),
        GraphSpec("square3x3", 9, tuple(square3x3), "square_lattice_patch", "graph_family_expansion"),
        GraphSpec("cube_d3", 8, tuple(cube8), "regular_degree_3", "graph_family_expansion"),
        GraphSpec("star8", 8, star8, "degree_heterogeneity_control", "graph_family_expansion"),
    ]


def mean_degree(n_qubits: int, edges: tuple[tuple[int, int], ...]) -> float:
    return float(2 * len(edges) / n_qubits)


def laplacian_gap(n_qubits: int, edges: tuple[tuple[int, int], ...]) -> float:
    adjacency = np.zeros((n_qubits, n_qubits), dtype=float)
    for i, j in edges:
        adjacency[i, j] = 1.0
        adjacency[j, i] = 1.0
    degree = np.diag(np.sum(adjacency, axis=1))
    laplacian = degree - adjacency
    vals = np.sort(np.linalg.eigvalsh(laplacian))
    return float(vals[1]) if len(vals) > 1 else 0.0


def build_graph_hamiltonian(
    n_qubits: int,
    edges: tuple[tuple[int, int], ...],
    rng: np.random.Generator,
) -> np.ndarray:
    xs, _, zs = cached_site_ops(n_qubits)
    dim = 2**n_qubits
    hamiltonian = np.zeros((dim, dim), dtype=complex)
    for i, j in edges:
        hamiltonian += -1.0 * (zs[i] @ zs[j])
    random_z = 0.19 * rng.normal(size=n_qubits)
    for idx in range(n_qubits):
        hamiltonian += -0.9 * xs[idx] - (0.7 + random_z[idx]) * zs[idx]
    return (hamiltonian + hamiltonian.conj().T) / 2.0


def fit_alpha_from_hamiltonian(
    hamiltonian: np.ndarray,
    n_qubits: int,
    basis: np.ndarray,
    max_steps: int,
) -> tuple[bool, float | None, float | None, float | None, int, str]:
    h_sector = basis.conj().T @ hamiltonian @ basis
    energies, eigenvectors = np.linalg.eigh((h_sector + h_sector.conj().T) / 2.0)
    op_energy = operator_in_energy_basis("Z", 0, n_qubits, basis, eigenvectors)
    coefficients = lanczos_coefficients(energies, op_energy, max_steps=max_steps)
    fit_valid, alpha, gamma, r2, _, _, status = fit_lanczos(coefficients)
    return fit_valid, alpha, gamma, r2, len(coefficients), status


def evaluate_graph_seed(
    spec: GraphSpec,
    seed: int,
    goe_ref: np.ndarray,
    poisson_ref: np.ndarray,
    sff_times: np.ndarray,
) -> Phase9Row:
    rng = np.random.default_rng(20260512 + 1000 * seed + 17 * len(spec.name))
    hamiltonian = build_graph_hamiltonian(spec.n_qubits, spec.edges, rng)
    certificate = certify(hamiltonian, spec.name, spec.n_qubits, [], sff_times, goe_ref, poisson_ref)
    md = mean_degree(spec.n_qubits, spec.edges)
    gap = laplacian_gap(spec.n_qubits, spec.edges)
    if not certificate.passed or certificate.basis is None:
        return Phase9Row(
            track="graph_family",
            graph=spec.name,
            seed=seed,
            n_qubits=spec.n_qubits,
            mean_degree=md,
            laplacian_gap=gap,
            certified=False,
            gate_reason=certificate.reason,
            fit_valid=False,
            alpha=None,
            gamma=None,
            r_squared=None,
            lanczos_count=0,
            status="not_extractable_gate_failed",
        )
    fit_valid, alpha, gamma, r2, count, status = fit_alpha_from_hamiltonian(
        hamiltonian, spec.n_qubits, certificate.basis, max_steps=48
    )
    return Phase9Row(
        track="graph_family",
        graph=spec.name,
        seed=seed,
        n_qubits=spec.n_qubits,
        mean_degree=md,
        laplacian_gap=gap,
        certified=True,
        gate_reason=certificate.reason,
        fit_valid=fit_valid,
        alpha=alpha if fit_valid else None,
        gamma=gamma if fit_valid else None,
        r_squared=r2,
        lanczos_count=count,
        status=status,
    )


def evaluate_n10_seed(name: str, edges: tuple[tuple[int, int], ...], seed: int) -> Phase9Row:
    n_qubits = 10
    rng = np.random.default_rng(20260513 + 1000 * seed + 19 * len(name))
    hamiltonian = build_graph_hamiltonian(n_qubits, edges, rng)
    energies, eigenvectors = np.linalg.eigh((hamiltonian + hamiltonian.conj().T) / 2.0)
    ratios = spacing_ratios(energies)
    mean_r = float(np.mean(ratios)) if ratios else None
    md = mean_degree(n_qubits, edges)
    gap = laplacian_gap(n_qubits, edges)
    if mean_r is None or not (0.50 <= mean_r <= 0.58):
        return Phase9Row(
            track="n10_scaling",
            graph=name,
            seed=seed,
            n_qubits=n_qubits,
            mean_degree=md,
            laplacian_gap=gap,
            certified=False,
            gate_reason="n10_spacing_not_in_goe_band",
            fit_valid=False,
            alpha=None,
            gamma=None,
            r_squared=None,
            lanczos_count=0,
            status="not_extractable_gate_failed",
        )
    basis = np.eye(2**n_qubits, dtype=complex)
    op_energy = operator_in_energy_basis("Z", 0, n_qubits, basis, eigenvectors)
    coefficients = lanczos_coefficients(energies, op_energy, max_steps=40)
    fit_valid, alpha, gamma, r2, _, _, status = fit_lanczos(coefficients)
    return Phase9Row(
        track="n10_scaling",
        graph=name,
        seed=seed,
        n_qubits=n_qubits,
        mean_degree=md,
        laplacian_gap=gap,
        certified=True,
        gate_reason="spacing_certified",
        fit_valid=fit_valid,
        alpha=alpha if fit_valid else None,
        gamma=gamma if fit_valid else None,
        r_squared=r2,
        lanczos_count=len(coefficients),
        status=status,
    )


def n10_edges(name: str) -> tuple[tuple[int, int], ...]:
    if name == "chain10":
        return tuple((idx, idx + 1) for idx in range(9))
    if name == "ring10":
        return tuple((idx, (idx + 1) % 10) for idx in range(10))
    if name == "ladder10":
        return tuple(
            list((idx, idx + 1) for idx in range(4))
            + list((5 + idx, 6 + idx) for idx in range(4))
            + list((idx, 5 + idx) for idx in range(5))
        )
    raise ValueError(f"unknown n10 graph {name}")


def summarize(rows: list[Phase9Row], track: str, graph: str) -> dict:
    subset = [row for row in rows if row.track == track and row.graph == graph]
    certified = [row for row in subset if row.certified]
    valid = [row for row in subset if row.fit_valid and row.alpha is not None]
    alpha_values = [float(row.alpha) for row in valid if row.alpha is not None]
    r2_values = [float(row.r_squared) for row in valid if row.r_squared is not None]
    mean_alpha, std_alpha, sem_alpha = mean_std_sem(alpha_values)
    mean_r2, _, _ = mean_std_sem(r2_values)
    md = subset[0].mean_degree if subset else None
    gap = subset[0].laplacian_gap if subset else None
    return {
        "track": track,
        "graph": graph,
        "n_qubits": subset[0].n_qubits if subset else None,
        "total": len(subset),
        "certified_count": len(certified),
        "fit_valid_count": len(valid),
        "mean_degree": md,
        "laplacian_gap": gap,
        "mean_alpha": mean_alpha,
        "std_alpha": std_alpha,
        "sem_alpha": sem_alpha,
        "mean_r_squared": mean_r2,
    }


def fit_connectivity(summaries: list[dict]) -> dict:
    usable = [
        row
        for row in summaries
        if row["track"] == "graph_family"
        and row["mean_alpha"] is not None
        and row["graph"] != "star8"
    ]
    if len(usable) < 3:
        return {"status": "insufficient_graph_family_rows"}
    x = np.array([float(row["mean_degree"]) for row in usable], dtype=float)
    y = np.array([float(row["mean_alpha"]) for row in usable], dtype=float)
    design = np.vstack([x, np.ones_like(x)]).T
    slope, intercept = np.linalg.lstsq(design, y, rcond=None)[0]
    predicted = slope * x + intercept
    residuals = y - predicted
    ss_res = float(np.sum(residuals**2))
    ss_tot = float(np.sum((y - np.mean(y)) ** 2))
    r_squared = 1.0 - ss_res / ss_tot if ss_tot > 0 else 0.0
    return {
        "status": "fit_reported",
        "model": "alpha = intercept + slope * mean_degree",
        "intercept": float(intercept),
        "slope": float(slope),
        "r_squared": r_squared,
        "residuals": {row["graph"]: float(resid) for row, resid in zip(usable, residuals)},
    }


def decide(summaries: list[dict], connectivity_fit: dict) -> dict:
    n8 = {row["graph"]: row for row in summaries if row["track"] == "graph_family"}
    n10 = {row["graph"]: row for row in summaries if row["track"] == "n10_scaling"}
    n8_order = [
        row["graph"]
        for row in sorted(
            [n8[name] for name in ["chain8", "ring8", "ladder8"] if n8.get(name, {}).get("mean_alpha") is not None],
            key=lambda row: float(row["mean_alpha"]),
        )
    ]
    n10_order = [
        row["graph"]
        for row in sorted(
            [n10[name] for name in ["chain10", "ring10", "ladder10"] if n10.get(name, {}).get("mean_alpha") is not None],
            key=lambda row: float(row["mean_alpha"]),
        )
    ]
    graph_family_enough = all(
        n8.get(name, {}).get("fit_valid_count", 0) >= 5
        for name in ["chain8", "ring8", "ladder8", "square3x3", "cube_d3"]
    )
    n10_direction = n10_order == ["chain10", "ring10", "ladder10"]
    n8_direction = n8_order == ["chain8", "ring8", "ladder8"]
    connectivity_ok = connectivity_fit.get("status") == "fit_reported" and connectivity_fit.get("r_squared", 0.0) >= 0.75
    if n8_direction and n10_direction and graph_family_enough and connectivity_ok:
        status = "phase9_partial_scaling_and_graph_family_pass"
        meaning = "The Krylov ordering survives N=10 directionally and graph-family alpha mostly follows mean degree."
    elif n8_direction and n10_direction:
        status = "phase9_directional_scaling_survives_graph_family_not_certified"
        meaning = "Chain/ring/ladder direction survives, but graph-family/connectivity validation is incomplete."
    else:
        status = "phase9_scaling_or_graph_family_failure"
        meaning = "The certified N=8 ordering does not survive the declared scaling or graph-family checks."
    return {
        "status": status,
        "meaning": meaning,
        "n8_chain_ring_ladder_order": n8_order,
        "n10_chain_ring_ladder_order": n10_order,
        "graph_family_enough_rows": bool(graph_family_enough),
        "connectivity_fit_ok": bool(connectivity_ok),
        "n12_status": "not_run_current_dense_energy_basis_method_boundary",
    }


def row_dict(row: Phase9Row) -> dict:
    return {
        "track": row.track,
        "graph": row.graph,
        "seed": row.seed,
        "n_qubits": row.n_qubits,
        "mean_degree": row.mean_degree,
        "laplacian_gap": row.laplacian_gap,
        "certified": bool(row.certified),
        "gate_reason": row.gate_reason,
        "fit_valid": bool(row.fit_valid),
        "alpha": row.alpha,
        "gamma": row.gamma,
        "r_squared": row.r_squared,
        "lanczos_count": row.lanczos_count,
        "status": row.status,
    }


def write_svg(path: Path, summaries: list[dict], connectivity_fit: dict) -> None:
    width = 880
    height = 520
    margin = 70
    usable = [row for row in summaries if row["mean_alpha"] is not None]
    if not usable:
        path.write_text("<svg xmlns=\"http://www.w3.org/2000/svg\"/>", encoding="utf-8")
        return
    max_x = max(float(row["mean_degree"]) for row in usable) + 0.2
    min_x = min(float(row["mean_degree"]) for row in usable) - 0.2
    max_y = max(float(row["mean_alpha"]) for row in usable) + 0.08
    min_y = max(0.0, min(float(row["mean_alpha"]) for row in usable) - 0.08)

    def point(row: dict) -> tuple[float, float]:
        x = margin + (width - 2 * margin) * (float(row["mean_degree"]) - min_x) / (max_x - min_x)
        y = height - margin - (height - 2 * margin) * (float(row["mean_alpha"]) - min_y) / (max_y - min_y)
        return x, y

    colors = {"graph_family": "#0f6bff", "n10_scaling": "#d95f02"}
    parts = []
    for row in usable:
        x, y = point(row)
        color = colors.get(row["track"], "#555")
        parts.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="6" fill="{color}"/>')
        parts.append(f'<text x="{x + 8:.2f}" y="{y - 8:.2f}" font-family="Arial" font-size="11">{row["graph"]}</text>')
    if connectivity_fit.get("status") == "fit_reported":
        slope = float(connectivity_fit["slope"])
        intercept = float(connectivity_fit["intercept"])
        x1 = min_x
        x2 = max_x
        y1 = slope * x1 + intercept
        y2 = slope * x2 + intercept
        p1 = {
            "mean_degree": x1,
            "mean_alpha": y1,
        }
        p2 = {
            "mean_degree": x2,
            "mean_alpha": y2,
        }
        sx1, sy1 = point(p1)
        sx2, sy2 = point(p2)
        parts.append(f'<line x1="{sx1:.2f}" y1="{sy1:.2f}" x2="{sx2:.2f}" y2="{sy2:.2f}" stroke="#333" stroke-width="2" stroke-dasharray="7 5"/>')
    svg = f"""<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">
  <rect width="100%" height="100%" fill="white"/>
  <line x1="{margin}" y1="{height - margin}" x2="{width - margin}" y2="{height - margin}" stroke="#222"/>
  <line x1="{margin}" y1="{margin}" x2="{margin}" y2="{height - margin}" stroke="#222"/>
  {' '.join(parts)}
  <text x="{width / 2}" y="28" text-anchor="middle" font-family="Arial" font-size="18">Krylov alpha vs mean degree</text>
  <text x="{width / 2}" y="{height - 22}" text-anchor="middle" font-family="Arial" font-size="13">mean degree</text>
  <text x="20" y="{height / 2}" text-anchor="middle" font-family="Arial" font-size="13" transform="rotate(-90 20 {height / 2})">mean alpha</text>
</svg>
"""
    path.write_text(svg, encoding="utf-8")


def main() -> None:
    rows: list[Phase9Row] = []
    specs = graph_specs()
    refs: dict[int, tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
    for n_qubits in sorted({spec.n_qubits for spec in specs}):
        sff_times = np.linspace(0.0, 60.0, 121)
        rng = np.random.default_rng(20260512 + n_qubits)
        goe_ref, poisson_ref = reference_sff(2**n_qubits, sff_times, rng, samples=6)
        refs[n_qubits] = (sff_times, goe_ref, poisson_ref)
    for spec in specs:
        sff_times, goe_ref, poisson_ref = refs[spec.n_qubits]
        for seed in range(12):
            rows.append(evaluate_graph_seed(spec, seed, goe_ref, poisson_ref, sff_times))

    for graph in ["chain10", "ring10", "ladder10"]:
        for seed in range(1):
            rows.append(evaluate_n10_seed(graph, n10_edges(graph), seed))

    summaries = []
    for spec in specs:
        summaries.append(summarize(rows, "graph_family", spec.name))
    for graph in ["chain10", "ring10", "ladder10"]:
        summaries.append(summarize(rows, "n10_scaling", graph))
    connectivity_fit = fit_connectivity(summaries)
    verdict = decide(summaries, connectivity_fit)
    svg_path = Path(__file__).with_suffix(".svg")
    write_svg(svg_path, summaries, connectivity_fit)
    output = {
        "task": "Phase 9 Krylov scaling and graph-family expansion",
        "scope": {
            "status": "scaling_replication_not_physical_scale_certification",
            "precommitment": {
                "scaling_prediction": "chain < ring < ladder should survive directionally at N=10; N=12 requires a separate sparse/matrix-free method",
                "connectivity_prediction": "for uniform-ish graph families, alpha should increase roughly with mean degree; star is a heterogeneity control, not part of the linear fit",
                "scaling_validated_rule": "requires N=12 plus graph-family fit; this artifact can at most give partial scaling",
            },
            "svg_plot": str(svg_path),
        },
        "n12_method_boundary": {
            "status": "not_run",
            "reason": "current method requires dense energy-basis diagonalization; N=12 needs sparse/matrix-free Liouvillian Lanczos",
            "dim_hilbert": 4096,
            "operator_entries": 4096 * 4096,
            "estimated_single_complex_operator_mib": 4096 * 4096 * 16 / (1024**2),
        },
        "summaries": summaries,
        "connectivity_fit": connectivity_fit,
        "rows": [row_dict(row) for row in rows],
        "verdict": verdict,
    }
    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()
