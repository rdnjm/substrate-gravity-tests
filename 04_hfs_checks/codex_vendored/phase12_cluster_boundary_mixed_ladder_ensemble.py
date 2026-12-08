"""Phase 12 mixed-ladder cluster-boundary ensemble.

This artifact runs the pre-registered mixed-ladder N=10 boundary series from
phase12_cluster_boundary_sharpening.py.  It asks whether the degree-2 versus
degree-3 Krylov-alpha separation is better described as a sharp boundary, a
smooth interpolation, or a mixed/noisy region.
"""

from __future__ import annotations

import argparse
import json
import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from phase10_n14_feasibility_probe import window_robust_summary
from phase10_topk_pauli_truncation import WALLCLOCK_GUARD_SECONDS, k_label, topk_lanczos
from phase9_matrix_free_liouvillian_lanczos import HamTerm


SEEDS_PER_GRAPH = 30
N_QUBITS = 10
MAX_STEPS = 24
THRESHOLD = 1e-10
ACTIVE_CAP = 10_000_000
K_VALUE = 100_000
INITIAL_OPERATOR = {(0, 1): 1.0 + 0.0j}
CACHE_PATH = Path(__file__).with_suffix(".cache.jsonl")
SVG_PATH = Path(__file__).with_suffix(".svg")

LOW_CLUSTER_DEGREE = (1.8571428571428572 + 2.0) / 2.0
LOW_CLUSTER_ALPHA = 0.4156079971577583
LADDER_DEGREE = 2.7142857142857144
LADDER_ALPHA = 0.7208044798891192
LINEAR_SLOPE = (LADDER_ALPHA - LOW_CLUSTER_ALPHA) / (LADDER_DEGREE - LOW_CLUSTER_DEGREE)


@dataclass(frozen=True)
class GraphSpec:
    name: str
    diagonal_count: int
    edges: tuple[tuple[int, int], ...]
    mean_degree: float
    predicted_alpha: float


def canonical_edges(edges: list[tuple[int, int]]) -> tuple[tuple[int, int], ...]:
    return tuple(sorted((min(i, j), max(i, j)) for i, j in edges if i != j))


def mixed_ladder_edges(n_rungs: int, diagonal_count: int) -> tuple[tuple[int, int], ...]:
    top = list(range(n_rungs))
    bottom = list(range(n_rungs, 2 * n_rungs))
    edges: list[tuple[int, int]] = []
    for idx in range(n_rungs - 1):
        edges.append((top[idx], top[idx + 1]))
        edges.append((bottom[idx], bottom[idx + 1]))
    for idx in range(n_rungs):
        edges.append((top[idx], bottom[idx]))
    for idx in range(min(diagonal_count, n_rungs - 1)):
        edges.append((top[idx], bottom[idx + 1]))
    return canonical_edges(edges)


def predicted_alpha(mean_degree: float) -> float:
    return float(LOW_CLUSTER_ALPHA + LINEAR_SLOPE * (mean_degree - LOW_CLUSTER_DEGREE))


def graph_specs() -> list[GraphSpec]:
    specs: list[GraphSpec] = []
    for diagonals in range(5):
        edges = mixed_ladder_edges(5, diagonals)
        degree = 2.0 * len(edges) / N_QUBITS
        specs.append(
            GraphSpec(
                name=f"mixed_ladder_n10_diag{diagonals}",
                diagonal_count=diagonals,
                edges=edges,
                mean_degree=degree,
                predicted_alpha=predicted_alpha(degree),
            )
        )
    return specs


def hamiltonian_terms_for_graph(spec: GraphSpec, seed: int) -> list[HamTerm]:
    rng = np.random.default_rng(20260630 + 1000 * seed + 17 * spec.diagonal_count)
    terms: list[HamTerm] = []
    for i, j in spec.edges:
        terms.append(((0, (1 << i) | (1 << j)), -1.0 + 0.0j))
    random_z = 0.19 * rng.normal(size=N_QUBITS)
    for idx in range(N_QUBITS):
        terms.append(((1 << idx, 0), -0.9 + 0.0j))
        terms.append(((0, 1 << idx), -(0.7 + float(random_z[idx])) + 0.0j))
    return terms


def key_for(row: dict) -> tuple[str, int]:
    return str(row["graph"]), int(row["seed"])


def load_cache() -> dict[tuple[str, int], dict]:
    rows: dict[tuple[str, int], dict] = {}
    if not CACHE_PATH.exists():
        return rows
    for line in CACHE_PATH.read_text(encoding="utf-8").splitlines():
        if line.strip():
            row = json.loads(line)
            rows[key_for(row)] = row
    return rows


def append_cache(row: dict) -> None:
    with CACHE_PATH.open("a", encoding="utf-8") as handle:
        handle.write(json.dumps(row, sort_keys=True) + "\n")


def planned_jobs(cache: dict[tuple[str, int], dict]) -> list[tuple[GraphSpec, int]]:
    jobs: list[tuple[GraphSpec, int]] = []
    for spec in graph_specs():
        for seed in range(SEEDS_PER_GRAPH):
            if (spec.name, seed) not in cache:
                jobs.append((spec, seed))
    return jobs


def row_for(spec: GraphSpec, seed: int) -> dict:
    coefficients, term_counts, step_seconds, dropped_counts, dropped_norms, cap_step, stopped, wall_seconds = topk_lanczos(
        hamiltonian_terms_for_graph(spec, seed),
        INITIAL_OPERATOR,
        k_value=K_VALUE,
        max_steps=MAX_STEPS,
        threshold=THRESHOLD,
        max_active_terms=ACTIVE_CAP,
        wallclock_guard_seconds=WALLCLOCK_GUARD_SECONDS,
    )
    robust = window_robust_summary(coefficients)
    valid = robust.get("status") == "window_robust_alpha_reported" and robust.get("alpha_median") is not None
    return {
        "track": "phase12_cluster_boundary_mixed_ladder_ensemble",
        "graph": spec.name,
        "seed": seed,
        "n_qubits": N_QUBITS,
        "diagonal_count": spec.diagonal_count,
        "edge_count": len(spec.edges),
        "mean_degree": spec.mean_degree,
        "predicted_alpha": spec.predicted_alpha,
        "hamiltonian_family": "symmetry_broken_mixed_field",
        "chaos_gate": "pre_applied_family_gate",
        "gate_reason": (
            "N=10 mixed-ladder rows use the previously calibrated "
            "symmetry-broken mixed-field Hamiltonian class."
        ),
        "k": k_label(K_VALUE),
        "k_value": K_VALUE,
        "threshold": THRESHOLD,
        "max_steps": MAX_STEPS,
        "wallclock_guard_seconds": WALLCLOCK_GUARD_SECONDS,
        "stopped_by_wallclock_guard": stopped,
        "wall_seconds": wall_seconds,
        "lanczos_count": len(coefficients),
        "coefficients": coefficients,
        "max_terms": max(term_counts, default=0),
        "final_terms": term_counts[-1] if term_counts else 0,
        "term_counts": term_counts,
        "step_seconds": step_seconds,
        "cap_hit": cap_step is not None,
        "cap_step": cap_step,
        "dropped_counts": dropped_counts,
        "dropped_norms": dropped_norms,
        "max_dropped_count": max(dropped_counts, default=0),
        "max_dropped_norm": max(dropped_norms, default=0.0),
        "valid_windows": robust.get("valid_windows", 0),
        "total_windows": robust.get("total_windows", 0),
        "alpha_median": robust.get("alpha_median"),
        "alpha_mean": robust.get("alpha_mean"),
        "alpha_window_std": robust.get("alpha_window_std"),
        "alpha_window_sem": robust.get("alpha_window_sem"),
        "min_alpha": robust.get("min_alpha"),
        "max_alpha": robust.get("max_alpha"),
        "median_r_squared": robust.get("median_r_squared"),
        "max_valid_window_end": robust.get("max_valid_window_end"),
        "window_status": robust.get("status"),
        "status": "window_robust_alpha_reported" if valid else "not_extractable_no_valid_windows",
    }


def run_missing(max_new: int | None) -> None:
    cache = load_cache()
    jobs = planned_jobs(cache)
    if max_new is not None:
        jobs = jobs[:max_new]
    for spec, seed in jobs:
        row = row_for(spec, seed)
        append_cache(row)
        print(
            json.dumps(
                {
                    "completed": key_for(row),
                    "status": row["status"],
                    "alpha_median": row["alpha_median"],
                    "valid_windows": row["valid_windows"],
                    "max_terms": row["max_terms"],
                    "wall_seconds": row["wall_seconds"],
                    "stopped_by_wallclock_guard": row["stopped_by_wallclock_guard"],
                },
                indent=2,
            ),
            flush=True,
        )


def mean_std_sem(values: list[float]) -> tuple[float | None, float | None, float | None]:
    if not values:
        return None, None, None
    mean = float(np.mean(values))
    if len(values) == 1:
        return mean, 0.0, 0.0
    std = float(np.std(values, ddof=1))
    return mean, std, float(std / math.sqrt(len(values)))


def summarize(rows: list[dict]) -> list[dict]:
    summaries: list[dict] = []
    for spec in graph_specs():
        subset = [row for row in rows if row["graph"] == spec.name]
        valid = [
            row
            for row in subset
            if row.get("status") == "window_robust_alpha_reported"
            and row.get("alpha_median") is not None
            and not row.get("stopped_by_wallclock_guard", False)
        ]
        values = [float(row["alpha_median"]) for row in valid]
        window_stds = [float(row.get("alpha_window_std") or 0.0) for row in valid]
        mean_alpha, std_alpha, sem_alpha = mean_std_sem(values)
        systematic = float(np.median(window_stds)) if window_stds else None
        combined = (
            math.sqrt(float(sem_alpha or 0.0) ** 2 + float(systematic or 0.0) ** 2)
            if mean_alpha is not None
            else None
        )
        residual = float(mean_alpha) - spec.predicted_alpha if mean_alpha is not None else None
        residual_sigma = (
            abs(residual) / combined
            if residual is not None and combined is not None and combined > 0
            else None
        )
        summaries.append(
            {
                "graph": spec.name,
                "diagonal_count": spec.diagonal_count,
                "mean_degree": spec.mean_degree,
                "rows_completed": len(subset),
                "valid_seed_count": len(valid),
                "guarded_seed_count": sum(1 for row in subset if row.get("stopped_by_wallclock_guard")),
                "mean_alpha": mean_alpha,
                "std_alpha": std_alpha,
                "statistical_se": sem_alpha,
                "median_window_systematic": systematic,
                "combined_uncertainty": combined,
                "predicted_alpha": spec.predicted_alpha,
                "prediction_residual": residual,
                "prediction_residual_sigma": residual_sigma,
                "median_valid_windows": float(np.median([row.get("valid_windows", 0) for row in valid])) if valid else None,
            }
        )
    return summaries


def adjacent_steps(summaries: list[dict]) -> list[dict]:
    out: list[dict] = []
    for left, right in zip(summaries, summaries[1:]):
        if left["mean_alpha"] is None or right["mean_alpha"] is None:
            out.append({"pair": f"{left['graph']}->{right['graph']}", "status": "missing"})
            continue
        gap = float(right["mean_alpha"]) - float(left["mean_alpha"])
        unc = math.sqrt(
            float(left["combined_uncertainty"] or 0.0) ** 2
            + float(right["combined_uncertainty"] or 0.0) ** 2
        )
        sigma = gap / unc if unc > 0 else float("inf")
        out.append(
            {
                "pair": f"{left['graph']}->{right['graph']}",
                "delta_alpha": gap,
                "combined_uncertainty": unc,
                "sigma": sigma,
                "clears_3sigma": bool(gap > 0 and sigma >= 3.0),
            }
        )
    return out


def decide(summaries: list[dict], steps: list[dict]) -> dict:
    powered = all(row["valid_seed_count"] >= 20 for row in summaries)
    means = [row["mean_alpha"] for row in summaries]
    monotone = all(float(b) >= float(a) for a, b in zip(means, means[1:]) if a is not None and b is not None)
    within_2sigma = all(
        row["prediction_residual_sigma"] is not None and row["prediction_residual_sigma"] <= 2.0
        for row in summaries
    )
    sharp_steps = [row for row in steps if row.get("clears_3sigma")]
    if not powered:
        status = "underpowered_no_boundary_claim"
        meaning = "At least one mixed-ladder graph has too few valid seeds."
    elif monotone and within_2sigma and not sharp_steps:
        status = "smooth_boundary_supported"
        meaning = "All five mixed-ladder points follow the pre-committed interpolation within 2 sigma."
    elif monotone and len(sharp_steps) == 1:
        status = "sharp_boundary_supported"
        meaning = "A single adjacent step clears 3 sigma while the sequence remains monotone."
    elif monotone:
        status = "mixed_monotone_boundary"
        meaning = "The response is monotone but does not match the smooth or sharp pre-committed endpoint."
    else:
        status = "nonmonotone_or_noisy_boundary"
        meaning = "Mixed-ladder topology introduces structure beyond a simple degree boundary."
    return {
        "status": status,
        "meaning": meaning,
        "powered": powered,
        "monotone": monotone,
        "all_points_within_2sigma_interpolation": within_2sigma,
        "sharp_3sigma_steps": sharp_steps,
    }


def make_svg(summaries: list[dict]) -> None:
    width, height = 760, 430
    left, right, top, bottom = 70, 30, 35, 60
    plot_w = width - left - right
    plot_h = height - top - bottom
    xs = [float(row["mean_degree"]) for row in summaries]
    ys = [float(row["mean_alpha"] or 0.0) for row in summaries]
    yerrs = [float(row["combined_uncertainty"] or 0.0) for row in summaries]
    y_min = min(min(ys) - max(yerrs), 0.3)
    y_max = max(max(ys) + max(yerrs), 1.1)
    x_min, x_max = min(xs) - 0.1, max(xs) + 0.1

    def xcoord(value: float) -> float:
        return left + plot_w * (value - x_min) / (x_max - x_min)

    def ycoord(value: float) -> float:
        return top + plot_h * (1.0 - (value - y_min) / (y_max - y_min))

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
        '<rect width="100%" height="100%" fill="white"/>',
        f'<line x1="{left}" y1="{top + plot_h}" x2="{left + plot_w}" y2="{top + plot_h}" stroke="#222"/>',
        f'<line x1="{left}" y1="{top}" x2="{left}" y2="{top + plot_h}" stroke="#222"/>',
        f'<text x="{width / 2}" y="{height - 16}" text-anchor="middle" font-family="Arial" font-size="14">mean degree</text>',
        f'<text x="18" y="{height / 2}" text-anchor="middle" transform="rotate(-90 18 {height / 2})" font-family="Arial" font-size="14">window-robust alpha</text>',
    ]
    pred_points = " ".join(
        f"{xcoord(float(row['mean_degree'])):.2f},{ycoord(float(row['predicted_alpha'])):.2f}"
        for row in summaries
    )
    parts.append(f'<polyline points="{pred_points}" fill="none" stroke="#999" stroke-dasharray="6 5" stroke-width="2"/>')
    for row in summaries:
        x = xcoord(float(row["mean_degree"]))
        y = ycoord(float(row["mean_alpha"] or 0.0))
        err = float(row["combined_uncertainty"] or 0.0)
        y_hi = ycoord(float(row["mean_alpha"] or 0.0) + err)
        y_lo = ycoord(float(row["mean_alpha"] or 0.0) - err)
        parts.append(f'<line x1="{x:.2f}" y1="{y_hi:.2f}" x2="{x:.2f}" y2="{y_lo:.2f}" stroke="#333"/>')
        parts.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="5" fill="#b84d3a"/>')
        parts.append(
            f'<text x="{x:.2f}" y="{y - 12:.2f}" text-anchor="middle" font-family="Arial" font-size="11">d{row["diagonal_count"]}</text>'
        )
    parts.append("</svg>")
    SVG_PATH.write_text("\n".join(parts), encoding="utf-8")


def analyze(include_rows: bool) -> dict:
    rows = list(load_cache().values())
    summaries = summarize(rows)
    steps = adjacent_steps(summaries)
    decision = decide(summaries, steps)
    make_svg(summaries)
    result = {
        "task": "phase12_cluster_boundary_mixed_ladder_ensemble",
        "rows_completed": len(rows),
        "rows_target": SEEDS_PER_GRAPH * len(graph_specs()),
        "precommitment": {
            "prediction_basis": "linear interpolation between N=14 degree-2-like cluster center and N=14 ladder center",
            "low_cluster_degree": LOW_CLUSTER_DEGREE,
            "low_cluster_alpha": LOW_CLUSTER_ALPHA,
            "ladder_degree": LADDER_DEGREE,
            "ladder_alpha": LADDER_ALPHA,
            "linear_slope": LINEAR_SLOPE,
            "smooth_rule": "5/5 points within 2 sigma of interpolation and no adjacent 3-sigma jump",
            "sharp_rule": "monotone sequence with exactly one adjacent 3-sigma jump",
            "mixed_rule": "monotone but neither smooth nor sharp",
            "noisy_rule": "nonmonotone or underpowered",
        },
        "summaries": summaries,
        "adjacent_steps": steps,
        "decision": decision,
        "svg": str(SVG_PATH.name),
    }
    if include_rows:
        result["rows"] = rows
    return result


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--max-new", type=int, default=None)
    parser.add_argument("--include-rows", action="store_true")
    args = parser.parse_args()
    run_missing(args.max_new)
    print(json.dumps(analyze(args.include_rows), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
