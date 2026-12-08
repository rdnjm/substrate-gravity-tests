"""Phase 8 regularized thermal OTOC diagnostic.

This artifact replaces the bare squared-commutator MSS comparison with the
regularized thermal OTOC form used in the chaos-bound literature:

    F_reg(t) = Tr[y W(t) y V y W(t) y V],  y = rho_beta^(1/4).

Pre-commitment before running:

1. chain ~= ring < ladder < denser graphs after regularization; the previous
   chain/ring split may partly be a fit-window artifact.
2. chaotic local c = lambda_L beta / (2 pi) should remain below one.
3. integrable and identity controls should not produce certified exponential
   chaos windows.
4. if integrable controls still produce apparent MSS violations, the fit
   extraction remains uncertified even after regularization.
"""

from __future__ import annotations

import json
import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np


I2 = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Z = np.array([[1, 0], [0, -1]], dtype=complex)


@dataclass(frozen=True)
class FitResult:
    beta: float
    lambda_l: float | None
    bound: float
    bound_ratio: float | None
    r_squared: float | None
    fit_points: int
    fit_window: tuple[float, float] | None
    c_initial: float
    c_max: float
    verdict: str


@dataclass(frozen=True)
class VariantResult:
    variant: str
    topology: str
    n_qubits: int
    beta: float
    seed_count: int
    usable_fit_count: int
    mean_bound_ratio: float | None
    std_bound_ratio: float | None
    mean_r_squared: float | None
    verdict_counts: dict[str, int]
    status: str


def kron_all(ops: list[np.ndarray]) -> np.ndarray:
    out = ops[0]
    for op in ops[1:]:
        out = np.kron(out, op)
    return out


def site_ops(n_qubits: int) -> tuple[list[np.ndarray], list[np.ndarray]]:
    xs = []
    zs = []
    for site in range(n_qubits):
        xs.append(kron_all([X if idx == site else I2 for idx in range(n_qubits)]))
        zs.append(kron_all([Z if idx == site else I2 for idx in range(n_qubits)]))
    return xs, zs


def topology_edges(topology: str, n_qubits: int) -> list[tuple[int, int]]:
    if topology == "chain":
        return [(idx, idx + 1) for idx in range(n_qubits - 1)]
    if topology == "ring":
        return [(idx, (idx + 1) % n_qubits) for idx in range(n_qubits)]
    if topology == "ladder":
        if n_qubits % 2:
            raise ValueError("ladder topology requires even N")
        half = n_qubits // 2
        edges = []
        for idx in range(half - 1):
            edges.append((idx, idx + 1))
            edges.append((half + idx, half + idx + 1))
        for idx in range(half):
            edges.append((idx, half + idx))
        return edges
    raise ValueError(f"unknown topology: {topology}")


def diagnostic_pairs(topology: str, n_qubits: int) -> list[tuple[int, int]]:
    if topology == "ladder":
        half = n_qubits // 2
        return [(0, half - 1), (0, n_qubits - 1), (1, half + 1)]
    return [(0, n_qubits - 1), (0, n_qubits // 2), (1, max(2, n_qubits - 2))]


def graph_hamiltonian(
    n_qubits: int,
    topology: str,
    rng: np.random.Generator,
    *,
    chaotic: bool,
) -> np.ndarray:
    xs, zs = site_ops(n_qubits)
    dim = 2**n_qubits
    hamiltonian = np.zeros((dim, dim), dtype=complex)
    edges = topology_edges(topology, n_qubits)
    edge_scale = 1.0 / math.sqrt(max(1.0, len(edges) / max(1, n_qubits)))

    for i, j in edges:
        coupling = edge_scale * (1.0 + (0.10 * rng.normal() if chaotic else 0.0))
        hamiltonian += -coupling * (zs[i] @ zs[j])

    for idx in range(n_qubits):
        hamiltonian += -1.05 * xs[idx]
        if chaotic:
            hamiltonian += -(0.47 + 0.06 * rng.normal()) * zs[idx]

    return (hamiltonian + hamiltonian.conj().T) / 2.0


def thermal_quarter_weights(energies: np.ndarray, beta: float) -> tuple[np.ndarray, float]:
    shifted = energies - float(np.min(energies))
    raw = np.exp(-beta * shifted)
    weights = raw / np.sum(raw)
    y = weights ** 0.25
    return y, float(abs(np.sum(weights) - 1.0))


def regularized_otoc_curve(
    hamiltonian: np.ndarray,
    n_qubits: int,
    beta: float,
    pairs: list[tuple[int, int]],
    times: np.ndarray,
) -> tuple[list[float], float]:
    energies, eigenvectors = np.linalg.eigh(hamiltonian)
    y_diag, trace_error = thermal_quarter_weights(energies, beta)
    y = np.diag(y_diag)
    _, zs = site_ops(n_qubits)
    pair_curves = []

    for w_site, v_site in pairs:
        w_energy = eigenvectors.conj().T @ zs[w_site] @ eigenvectors
        v_energy = eigenvectors.conj().T @ zs[v_site] @ eigenvectors
        curve = []
        for time in times:
            phase = np.exp(1j * (energies[:, None] - energies[None, :]) * time)
            w_t = phase * w_energy
            ywty = y_diag[:, None] * w_t * y_diag[None, :]
            f_reg = np.trace(ywty @ v_energy @ ywty @ v_energy)
            # For finite systems this raw regularized form can have a nonzero
            # offset.  Subtract C(0) later in the fit code; keep the direct
            # literature expression here.
            c_reg = 2.0 * (1.0 - float(np.real(f_reg)))
            curve.append(max(0.0, c_reg))
        pair_curves.append(curve)

    return list(np.mean(pair_curves, axis=0)), trace_error


def find_fit_block(times: np.ndarray, values_in: list[float]) -> tuple[list[int], str]:
    values = np.array(values_in, dtype=float)
    shifted = values - values[0]
    shifted = np.maximum(shifted, 0.0)
    c_sat = float(np.max(shifted))
    if c_sat <= 1e-9:
        return [], "flat_after_initial_offset_subtraction"

    diffs = np.diff(shifted)
    start = None
    for idx in range(0, len(diffs) - 2):
        window = diffs[idx : idx + 3]
        if shifted[idx] > 1e-8 and np.all(window > -1e-10) and np.sum(window > 1e-9) >= 2:
            start = idx
            break
    if start is None:
        return [], "no_three_step_monotone_growth"

    upper = 0.30 * c_sat
    candidates = [
        idx for idx in range(start, len(shifted)) if 1e-8 < shifted[idx] <= upper
    ]
    if not candidates:
        return [], "no_points_before_30_percent_saturation"

    block = [candidates[0]]
    for idx in candidates[1:]:
        if idx == block[-1] + 1:
            block.append(idx)
        else:
            break
    if len(block) < 4:
        return block, "contiguous_window_too_short"
    return block, "fit_window_selected"


def fit_regularized_growth(times: np.ndarray, values: list[float], beta: float) -> FitResult:
    shifted = np.maximum(np.array(values, dtype=float) - float(values[0]), 0.0)
    bound = 2.0 * math.pi / beta
    block, reason = find_fit_block(times, values)
    if len(block) < 4:
        return FitResult(
            beta=beta,
            lambda_l=None,
            bound=bound,
            bound_ratio=None,
            r_squared=None,
            fit_points=len(block),
            fit_window=None,
            c_initial=float(values[0]),
            c_max=float(max(values)),
            verdict=reason,
        )

    x = times[block]
    y = np.log(shifted[block])
    design = np.vstack([x, np.ones_like(x)]).T
    slope, intercept = np.linalg.lstsq(design, y, rcond=None)[0]
    predicted = slope * x + intercept
    ss_res = float(np.sum((y - predicted) ** 2))
    ss_tot = float(np.sum((y - np.mean(y)) ** 2))
    r_squared = 1.0 - ss_res / ss_tot if ss_tot > 0 else 0.0
    ratio = float(slope / bound)

    if slope <= 0:
        verdict = "nonpositive_growth"
    elif r_squared < 0.75:
        verdict = "poor_exponential_window"
    elif ratio > 1.05:
        verdict = "apparent_bound_violation_requires_diagnostics"
    elif ratio > 0.8:
        verdict = "near_bound_candidate"
    else:
        verdict = "regularized_subsaturation_candidate"

    return FitResult(
        beta=beta,
        lambda_l=float(slope),
        bound=bound,
        bound_ratio=ratio,
        r_squared=float(r_squared),
        fit_points=len(block),
        fit_window=(float(x[0]), float(x[-1])),
        c_initial=float(values[0]),
        c_max=float(max(values)),
        verdict=verdict,
    )


def aggregate_fits(
    variant: str,
    topology: str,
    n_qubits: int,
    beta: float,
    fits: list[FitResult],
) -> VariantResult:
    ratios = [fit.bound_ratio for fit in fits if fit.bound_ratio is not None]
    r2s = [fit.r_squared for fit in fits if fit.r_squared is not None]
    counts: dict[str, int] = {}
    for fit in fits:
        counts[fit.verdict] = counts.get(fit.verdict, 0) + 1

    if not ratios:
        status = "no_certified_growth_window"
    else:
        mean_ratio = float(np.mean(ratios))
        std_ratio = float(np.std(ratios, ddof=1)) if len(ratios) > 1 else 0.0
        if any(ratio > 1.05 for ratio in ratios):
            status = "apparent_bound_violation_requires_diagnostics"
        elif mean_ratio < 0.05:
            status = "no_chaos_floor"
        elif std_ratio > 0.35:
            status = "unstable_regularized_ratio"
        elif mean_ratio < 0.8:
            status = "regularized_subsaturation"
        else:
            status = "near_bound_candidate"

    return VariantResult(
        variant=variant,
        topology=topology,
        n_qubits=n_qubits,
        beta=beta,
        seed_count=len(fits),
        usable_fit_count=len(ratios),
        mean_bound_ratio=float(np.mean(ratios)) if ratios else None,
        std_bound_ratio=float(np.std(ratios, ddof=1)) if len(ratios) > 1 else (0.0 if ratios else None),
        mean_r_squared=float(np.mean(r2s)) if r2s else None,
        verdict_counts=counts,
        status=status,
    )


def run_variant(
    variant: str,
    topology: str,
    n_qubits: int,
    betas: list[float],
    seeds: list[int],
    times: np.ndarray,
    *,
    chaotic: bool,
) -> list[VariantResult]:
    by_beta: dict[float, list[FitResult]] = {beta: [] for beta in betas}
    pairs = diagnostic_pairs(topology, n_qubits)
    for seed in seeds:
        rng = np.random.default_rng(seed + 97 * n_qubits + 11 * len(topology))
        hamiltonian = graph_hamiltonian(n_qubits, topology, rng, chaotic=chaotic)
        for beta in betas:
            curve, trace_error = regularized_otoc_curve(hamiltonian, n_qubits, beta, pairs, times)
            if trace_error > 1e-10:
                raise RuntimeError(f"bad thermal normalization: {trace_error}")
            by_beta[beta].append(fit_regularized_growth(times, curve, beta))

    return [
        aggregate_fits(variant, topology, n_qubits, beta, by_beta[beta])
        for beta in betas
    ]


def identity_control(n_qubits: int, betas: list[float], times: np.ndarray) -> list[VariantResult]:
    dim = 2**n_qubits
    hamiltonian = np.zeros((dim, dim), dtype=complex)
    by_beta: dict[float, list[FitResult]] = {beta: [] for beta in betas}
    for beta in betas:
        curve, _ = regularized_otoc_curve(
            hamiltonian,
            n_qubits,
            beta,
            diagnostic_pairs("chain", n_qubits),
            times,
        )
        by_beta[beta].append(fit_regularized_growth(times, curve, beta))
    return [
        aggregate_fits("identity_control_N6", "chain", n_qubits, beta, by_beta[beta])
        for beta in betas
    ]


def variant_dict(row: VariantResult) -> dict:
    return {
        "variant": row.variant,
        "topology": row.topology,
        "n_qubits": row.n_qubits,
        "beta": row.beta,
        "seed_count": row.seed_count,
        "usable_fit_count": row.usable_fit_count,
        "mean_bound_ratio": row.mean_bound_ratio,
        "std_bound_ratio": row.std_bound_ratio,
        "mean_r_squared": row.mean_r_squared,
        "verdict_counts": row.verdict_counts,
        "status": row.status,
    }


def write_svg(path: Path, rows: list[VariantResult]) -> None:
    width = 760
    height = 420
    margin = 58
    betas = sorted({row.beta for row in rows})
    topo_rows = {
        topology: [
            row
            for row in rows
            if row.topology == topology and row.n_qubits == 8 and row.mean_bound_ratio is not None
        ]
        for topology in ["chain", "ring", "ladder"]
    }
    topo_rows = {key: value for key, value in topo_rows.items() if value}
    if not topo_rows:
        path.write_text("<svg xmlns=\"http://www.w3.org/2000/svg\"/>", encoding="utf-8")
        return

    max_y = max(row.mean_bound_ratio for values in topo_rows.values() for row in values)
    max_y = max(max_y, 1.0)
    colors = {"chain": "#0f6bff", "ring": "#20844a", "ladder": "#a24f00"}

    def point(beta: float, ratio: float) -> tuple[float, float]:
        x = margin + (width - 2 * margin) * (beta - min(betas)) / (max(betas) - min(betas))
        y = height - margin - (height - 2 * margin) * ratio / max_y
        return x, y

    parts = []
    for topology, values in topo_rows.items():
        values.sort(key=lambda row: row.beta)
        poly = " ".join(
            f"{point(row.beta, row.mean_bound_ratio)[0]:.2f},{point(row.beta, row.mean_bound_ratio)[1]:.2f}"
            for row in values
        )
        parts.append(f'<polyline points="{poly}" fill="none" stroke="{colors[topology]}" stroke-width="4"/>')
        for row in values:
            x, y = point(row.beta, row.mean_bound_ratio)
            parts.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="4" fill="{colors[topology]}"/>')

    y_bound = height - margin - (height - 2 * margin) / max_y
    legend = []
    for idx, topology in enumerate(topo_rows):
        y = 70 + 22 * idx
        legend.append(f'<line x1="590" y1="{y}" x2="625" y2="{y}" stroke="{colors[topology]}" stroke-width="4"/>')
        legend.append(f'<text x="635" y="{y + 4}" font-family="Arial" font-size="13">{topology}</text>')

    svg = f"""<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">
  <rect width="100%" height="100%" fill="white"/>
  <line x1="{margin}" y1="{height - margin}" x2="{width - margin}" y2="{height - margin}" stroke="#222"/>
  <line x1="{margin}" y1="{margin}" x2="{margin}" y2="{height - margin}" stroke="#222"/>
  <line x1="{margin}" y1="{y_bound}" x2="{width - margin}" y2="{y_bound}" stroke="#aa3333" stroke-dasharray="8 5"/>
  {' '.join(parts)}
  {' '.join(legend)}
  <text x="{width / 2}" y="28" text-anchor="middle" font-family="Arial" font-size="18">N=8 regularized OTOC ratio by topology</text>
  <text x="{width / 2}" y="{height - 14}" text-anchor="middle" font-family="Arial" font-size="13">beta</text>
  <text x="18" y="{height / 2}" text-anchor="middle" font-family="Arial" font-size="13" transform="rotate(-90 18 {height / 2})">lambda_L / (2 pi / beta)</text>
  <text x="{width - 190}" y="{y_bound - 8}" font-family="Arial" font-size="13" fill="#aa3333">MSS ratio = 1</text>
</svg>
"""
    path.write_text(svg, encoding="utf-8")


def main() -> None:
    betas = [0.5, 1.0, 2.0]
    times = np.linspace(0.0, 5.0, 21)
    seeds = list(range(3))

    chaotic_rows: list[VariantResult] = []
    for topology in ["chain", "ring", "ladder"]:
        for n_qubits in [6, 8]:
            chaotic_rows.extend(
                run_variant(
                    f"regularized_chaotic_{topology}_N{n_qubits}",
                    topology,
                    n_qubits,
                    betas,
                    seeds,
                    times,
                    chaotic=True,
                )
            )

    control_rows: list[VariantResult] = []
    for n_qubits in [6]:
        control_rows.extend(
            run_variant(
                f"regularized_integrable_chain_N{n_qubits}",
                "chain",
                n_qubits,
                betas,
                seeds,
                times,
                chaotic=False,
            )
        )
    control_rows.extend(identity_control(6, betas, times))

    rng = np.random.default_rng(9901)
    nonhermitian = rng.normal(size=(64, 64)) + 1j * rng.normal(size=(64, 64))
    nonhermitian_status = {
        "variant": "nonhermitian_invalid_control_N6",
        "hermiticity_error": float(np.linalg.norm(nonhermitian - nonhermitian.conj().T)),
        "status": "invalid_nonhermitian_control_detected",
    }

    svg_path = Path(__file__).with_suffix(".svg")
    write_svg(svg_path, chaotic_rows)

    chaotic_warnings = [
        variant_dict(row)
        for row in chaotic_rows
        if row.status == "apparent_bound_violation_requires_diagnostics"
    ]
    integrable_warnings = [
        variant_dict(row)
        for row in control_rows
        if row.variant.startswith("regularized_integrable")
        and row.status == "apparent_bound_violation_requires_diagnostics"
    ]
    beta_05_n8 = {
        row.topology: row.mean_bound_ratio
        for row in chaotic_rows
        if row.n_qubits == 8 and row.beta == 0.5
    }
    beta_1_n8 = {
        row.topology: row.mean_bound_ratio
        for row in chaotic_rows
        if row.n_qubits == 8 and row.beta == 1.0
    }
    identity_flat = all(row.status == "no_certified_growth_window" for row in control_rows if row.variant.startswith("identity"))

    if integrable_warnings:
        status = "regularized_otoc_integrable_control_warning"
        meaning = (
            "Regularization did not by itself certify the finite-size MSS "
            "comparison: integrable controls still produce apparent exponential "
            "windows under the present fit rule."
        )
    elif chaotic_warnings:
        status = "regularized_otoc_chaotic_bound_warning"
        meaning = (
            "Integrable controls are clean, but chaotic local rows still require "
            "diagnostics before any bound comparison can be claimed."
        )
    else:
        status = "regularized_otoc_diagnostic_passed_small_n"
        meaning = (
            "Regularized OTOC removes the earlier low-temperature warning at this "
            "small size.  Large-N work remains required for a signature claim."
        )

    result = {
        "task": "Phase 8 regularized thermal OTOC diagnostic",
        "scope": {
            "status": "regularized_otoc_small_exact_diagonalization",
            "regularized_form": "F_reg(t)=Tr[y W(t) y V y W(t) y V], y=rho_beta^(1/4)",
            "comparison_quantity": "C_reg_shifted(t)=2(1-Re F_reg(t))-C_reg(0)",
            "not_claimed": ["large-N Lyapunov exponent", "real-universe signature"],
        },
        "precommitment": {
            "predicted_ordering": "chain approximately ring < ladder < denser graphs",
            "predicted_bounds": {
                "chaotic_local_beta_0_5": "c < 0.95",
                "chaotic_local_beta_1_0": "c < 0.85",
                "integrable": "c < 0.05 or no certified exponential window",
                "identity": "zero/no certified growth",
            },
            "falsifier_for_this_artifact": (
                "integrable controls still produce apparent bound violations or "
                "chain/ring split remains large without a clear geometric reason"
            ),
        },
        "parameters": {
            "betas": betas,
            "times": [float(value) for value in times],
            "seeds_per_chaotic_point": len(seeds),
            "topologies": ["chain", "ring", "ladder"],
            "n_values": [6, 8],
            "svg_plot": str(svg_path),
        },
        "chaotic_regularized_results": [variant_dict(row) for row in chaotic_rows],
        "control_results": [variant_dict(row) for row in control_rows],
        "nonhermitian_control": nonhermitian_status,
        "summary_metrics": {
            "beta_0_5_n8_topology_ratios": beta_05_n8,
            "beta_1_0_n8_topology_ratios": beta_1_n8,
            "chaotic_warning_count": len(chaotic_warnings),
            "integrable_warning_count": len(integrable_warnings),
            "identity_control_flat": identity_flat,
        },
        "post_run_interpretation": {
            "chain_ring_caveat": (
                "If chain and ring remain separated after regularization, the "
                "boundary-condition effect is not removed by the y=rho^(1/4) form "
                "and must be studied separately from coordination-number effects."
            ),
            "status_meaning": meaning,
        },
        "verdict": {
            "status": status,
            "meaning": meaning,
        },
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
