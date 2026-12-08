"""Phase 9 window-robust Krylov alpha extraction.

This artifact revalidates the load-bearing N=8 Krylov topology signature using
an alpha estimator over a pre-declared family of fit windows.  Window variation
is included as a systematic uncertainty.
"""

from __future__ import annotations

import json
import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from phase8_krylov_complexity_topology_observable import (
    evaluate_seed,
    mean_std_sem,
)
from phase8_certified_regularized_otoc_rerun import reference_sff


TOPOLOGIES = ["chain", "ring", "ladder"]
N_QUBITS = 8
SEEDS_PER_TOPOLOGY = 30
STARTS = [2, 3, 4, 5, 6]
ENDS = [12, 14, 16, 18, 20]
MIN_WIDTH = 8
R2_THRESHOLD = 0.90
PRIMARY_ESTIMATOR = "median"


WINDOWS = [(start, end) for start in STARTS for end in ENDS if end - start >= MIN_WIDTH]


@dataclass(frozen=True)
class WindowSeedRow:
    topology: str
    seed: int
    certified: bool
    gate_reason: str
    valid_windows: int
    total_windows: int
    alpha_median: float | None
    alpha_mean: float | None
    alpha_window_std: float | None
    alpha_window_sem: float | None
    min_alpha: float | None
    max_alpha: float | None
    median_r_squared: float | None
    status: str
    window_rows: list[dict]


def fit_window(coefficients: list[float], start: int, end: int) -> dict:
    if len(coefficients) < end or end - start < MIN_WIDTH:
        return {
            "window": [start, end],
            "valid": False,
            "alpha": None,
            "gamma": None,
            "r_squared": None,
            "status": "window_unavailable",
        }
    x = np.arange(1, len(coefficients) + 1, dtype=float)[start:end]
    y = np.array(coefficients[start:end], dtype=float)
    design = np.vstack([x, np.ones_like(x)]).T
    alpha, gamma = np.linalg.lstsq(design, y, rcond=None)[0]
    predicted = alpha * x + gamma
    ss_res = float(np.sum((y - predicted) ** 2))
    ss_tot = float(np.sum((y - np.mean(y)) ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 0.0
    valid = r2 >= R2_THRESHOLD and 0.05 <= float(alpha) <= 10.0
    return {
        "window": [start, end],
        "valid": bool(valid),
        "alpha": float(alpha),
        "gamma": float(gamma),
        "r_squared": r2,
        "status": "valid" if valid else "r2_or_alpha_failed",
    }


def robust_row(topology: str, seed: int, sff_times: np.ndarray, goe_ref: np.ndarray, poisson_ref: np.ndarray) -> WindowSeedRow:
    base = evaluate_seed(topology, seed, N_QUBITS, sff_times, goe_ref, poisson_ref)
    if not base.certified:
        return WindowSeedRow(
            topology=topology,
            seed=seed,
            certified=False,
            gate_reason=base.gate_reason,
            valid_windows=0,
            total_windows=len(WINDOWS),
            alpha_median=None,
            alpha_mean=None,
            alpha_window_std=None,
            alpha_window_sem=None,
            min_alpha=None,
            max_alpha=None,
            median_r_squared=None,
            status="not_extractable_gate_failed",
            window_rows=[],
        )

    window_rows = [fit_window(base.coefficients, start, end) for start, end in WINDOWS]
    valid = [row for row in window_rows if row["valid"] and row["alpha"] is not None]
    if not valid:
        return WindowSeedRow(
            topology=topology,
            seed=seed,
            certified=True,
            gate_reason=base.gate_reason,
            valid_windows=0,
            total_windows=len(WINDOWS),
            alpha_median=None,
            alpha_mean=None,
            alpha_window_std=None,
            alpha_window_sem=None,
            min_alpha=None,
            max_alpha=None,
            median_r_squared=None,
            status="no_valid_windows",
            window_rows=window_rows,
        )

    alphas = [float(row["alpha"]) for row in valid]
    r2s = [float(row["r_squared"]) for row in valid if row["r_squared"] is not None]
    _, std, sem = mean_std_sem(alphas)
    return WindowSeedRow(
        topology=topology,
        seed=seed,
        certified=True,
        gate_reason=base.gate_reason,
        valid_windows=len(valid),
        total_windows=len(WINDOWS),
        alpha_median=float(np.median(alphas)),
        alpha_mean=float(np.mean(alphas)),
        alpha_window_std=std,
        alpha_window_sem=sem,
        min_alpha=float(min(alphas)),
        max_alpha=float(max(alphas)),
        median_r_squared=float(np.median(r2s)) if r2s else None,
        status="window_robust_alpha_reported",
        window_rows=window_rows,
    )


def summarize(rows: list[WindowSeedRow], estimator: str) -> list[dict]:
    summaries = []
    for topology in TOPOLOGIES:
        subset = [row for row in rows if row.topology == topology]
        valid = [
            row
            for row in subset
            if row.status == "window_robust_alpha_reported"
            and getattr(row, f"alpha_{estimator}") is not None
        ]
        alpha_values = [float(getattr(row, f"alpha_{estimator}")) for row in valid]
        window_stds = [float(row.alpha_window_std or 0.0) for row in valid]
        mean_alpha, std_alpha, sem_alpha = mean_std_sem(alpha_values)
        systematic = float(np.median(window_stds)) if window_stds else None
        combined = math.sqrt(float(sem_alpha or 0.0) ** 2 + float(systematic or 0.0) ** 2) if mean_alpha is not None else None
        summaries.append(
            {
                "topology": topology,
                "total": len(subset),
                "certified_count": sum(1 for row in subset if row.certified),
                "valid_seed_count": len(valid),
                "mean_alpha": mean_alpha,
                "std_alpha": std_alpha,
                "statistical_se": sem_alpha,
                "median_window_systematic": systematic,
                "combined_uncertainty": combined,
                "median_valid_windows": float(np.median([row.valid_windows for row in valid])) if valid else None,
            }
        )
    return summaries


def adjacent_tests(summaries: list[dict]) -> list[dict]:
    out = []
    by_topology = {row["topology"]: row for row in summaries}
    for left_name, right_name in zip(TOPOLOGIES, TOPOLOGIES[1:]):
        left = by_topology[left_name]
        right = by_topology[right_name]
        if left["mean_alpha"] is None or right["mean_alpha"] is None:
            out.append({"pair": f"{left_name}->{right_name}", "passes": False, "reason": "missing_mean"})
            continue
        gap = float(right["mean_alpha"]) - float(left["mean_alpha"])
        combined_gap_uncertainty = math.sqrt(
            float(left["combined_uncertainty"] or 0.0) ** 2
            + float(right["combined_uncertainty"] or 0.0) ** 2
        )
        sigma = gap / combined_gap_uncertainty if combined_gap_uncertainty > 0 else float("inf")
        out.append(
            {
                "pair": f"{left_name}->{right_name}",
                "gap": gap,
                "combined_gap_uncertainty": combined_gap_uncertainty,
                "sigma": sigma,
                "passes_3sigma": bool(gap > 0 and sigma >= 3.0),
                "passes_2sigma": bool(gap > 0 and sigma >= 2.0),
            }
        )
    return out


def decide(summaries: list[dict]) -> dict:
    ordered = sorted(
        [row for row in summaries if row["mean_alpha"] is not None],
        key=lambda row: float(row["mean_alpha"]),
    )
    observed_order = [row["topology"] for row in ordered]
    tests = adjacent_tests(summaries)
    if observed_order != TOPOLOGIES:
        status = "n8_krylov_certification_retired_wrong_order"
        meaning = "Window-robust alpha extraction does not preserve chain < ring < ladder."
    elif all(test["passes_3sigma"] for test in tests):
        status = "n8_krylov_certification_survives_window_robust"
        meaning = "The N=8 Krylov topology signature survives with window-systematic uncertainty included."
    elif all(test["passes_2sigma"] for test in tests):
        status = "n8_krylov_ordering_supported_not_certified"
        meaning = "The N=8 ordering survives but not at the pre-committed 3-sigma combined-uncertainty threshold."
    else:
        status = "n8_krylov_certification_retired_uncertainty_overlap"
        meaning = "Window-systematic uncertainty overlaps at least one adjacent topology gap."
    return {
        "status": status,
        "meaning": meaning,
        "primary_estimator": PRIMARY_ESTIMATOR,
        "observed_order": observed_order,
        "adjacent_tests": tests,
    }


def row_dict(row: WindowSeedRow) -> dict:
    return {
        "topology": row.topology,
        "seed": row.seed,
        "certified": row.certified,
        "gate_reason": row.gate_reason,
        "valid_windows": row.valid_windows,
        "total_windows": row.total_windows,
        "alpha_median": row.alpha_median,
        "alpha_mean": row.alpha_mean,
        "alpha_window_std": row.alpha_window_std,
        "alpha_window_sem": row.alpha_window_sem,
        "min_alpha": row.min_alpha,
        "max_alpha": row.max_alpha,
        "median_r_squared": row.median_r_squared,
        "status": row.status,
        "window_rows": row.window_rows,
    }


def write_svg(path: Path, summaries: list[dict]) -> None:
    width = 760
    height = 430
    margin = 70
    values = [row for row in summaries if row["mean_alpha"] is not None]
    if not values:
        path.write_text('<svg xmlns="http://www.w3.org/2000/svg"/>', encoding="utf-8")
        return
    max_y = max(float(row["mean_alpha"]) + float(row["combined_uncertainty"] or 0.0) for row in values)
    colors = {"chain": "#0f6bff", "ring": "#d95f02", "ladder": "#20844a"}
    parts = []
    bar_w = 84
    for idx, row in enumerate(values):
        x = margin + idx * ((width - 2 * margin) / max(1, len(values) - 1))
        alpha = float(row["mean_alpha"])
        bar_h = (height - 2 * margin) * alpha / max_y
        y = height - margin - bar_h
        parts.append(f'<rect x="{x - bar_w/2:.2f}" y="{y:.2f}" width="{bar_w}" height="{bar_h:.2f}" fill="{colors[row["topology"]]}"/>')
        err = (height - 2 * margin) * float(row["combined_uncertainty"] or 0.0) / max_y
        parts.append(f'<line x1="{x:.2f}" y1="{y - err:.2f}" x2="{x:.2f}" y2="{y + err:.2f}" stroke="#222" stroke-width="2"/>')
        parts.append(f'<text x="{x:.2f}" y="{height - 32}" text-anchor="middle" font-family="Arial" font-size="13">{row["topology"]}</text>')
    svg = f"""<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">
  <rect width="100%" height="100%" fill="white"/>
  <line x1="{margin}" y1="{height - margin}" x2="{width - margin}" y2="{height - margin}" stroke="#222"/>
  <line x1="{margin}" y1="{margin}" x2="{margin}" y2="{height - margin}" stroke="#222"/>
  {' '.join(parts)}
  <text x="{width/2}" y="28" text-anchor="middle" font-family="Arial" font-size="18">N=8 window-robust Krylov alpha</text>
  <text x="20" y="{height/2}" text-anchor="middle" font-family="Arial" font-size="13" transform="rotate(-90 20 {height/2})">alpha</text>
</svg>
"""
    path.write_text(svg, encoding="utf-8")


def main() -> None:
    sff_times = np.linspace(0.0, 60.0, 121)
    rng = np.random.default_rng(20260508)
    goe_ref, poisson_ref = reference_sff(2**N_QUBITS, sff_times, rng, samples=10)
    rows = [
        robust_row(topology, seed, sff_times, goe_ref, poisson_ref)
        for topology in TOPOLOGIES
        for seed in range(SEEDS_PER_TOPOLOGY)
    ]
    summaries = summarize(rows, PRIMARY_ESTIMATOR)
    verdict = decide(summaries)
    svg_path = Path(__file__).with_suffix(".svg")
    write_svg(svg_path, summaries)
    output = {
        "task": "Phase 9 window-robust alpha extraction",
        "scope": {
            "status": "n8_certification_revalidation",
            "precommitment": {
                "window_family": [list(window) for window in WINDOWS],
                "validity_threshold": f"R2 >= {R2_THRESHOLD}",
                "primary_estimator": PRIMARY_ESTIMATOR,
                "reported_secondary_estimator": "mean",
                "decision_rule": "adjacent topology gaps must be >= 3 times combined uncertainty",
                "combined_uncertainty": "quadrature of seed statistical SE and median per-seed window systematic",
            },
            "svg_plot": str(svg_path),
        },
        "parameters": {
            "n_qubits": N_QUBITS,
            "seeds_per_topology": SEEDS_PER_TOPOLOGY,
            "topologies": TOPOLOGIES,
            "initial_operator": "Z_0",
        },
        "summaries": summaries,
        "rows": [row_dict(row) for row in rows],
        "verdict": verdict,
    }
    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()
