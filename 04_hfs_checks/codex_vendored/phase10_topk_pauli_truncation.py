"""Phase 10 Stage 1.5 top-K Pauli truncation validation.

The N=14 feasibility probe showed that ladder reaches a robust fit window but
is not practical for ensembles under the uncompressed Pauli-string
representation.  This artifact tests the simplest truncation upgrade:
after each Krylov step, retain only the K largest-magnitude Pauli coefficients.

This is a method-validation artifact.  It does not run N=14 ladder ensembles.
"""

from __future__ import annotations

import argparse
import json
import math
import time
from pathlib import Path

import numpy as np

from phase8_krylov_complexity_topology_observable import fit_lanczos
from phase9_matrix_free_liouvillian_lanczos import (
    HamTerm,
    SparseOp,
    dense_alpha,
    hamiltonian_terms,
    liouvillian_action,
    sparse_add_scaled,
    sparse_dot,
    sparse_lanczos,
    sparse_norm,
    sparse_scaled,
)
from phase10_n14_feasibility_probe import window_robust_summary


TOPOLOGIES = ["chain", "ring", "ladder"]
N8_SEEDS = [0, 1, 2]
N12_SEEDS = [0]
K_VALUES: list[int | None] = [10_000, 100_000, 1_000_000, None]
THRESHOLD = 1e-10
N8_THRESHOLD = 1e-15
N8_MAX_STEPS = 32
N12_MAX_STEPS = 24
ACTIVE_CAP = 10_000_000
WALLCLOCK_GUARD_SECONDS = 1800.0
CACHE_PATH = Path(__file__).with_suffix(".cache.jsonl")
ALPHA_EQUIVALENCE_TOLERANCE = 1e-5
K_STABILITY_ABSOLUTE_TOLERANCE = 0.02


def k_label(k_value: int | None) -> str:
    return "inf" if k_value is None else str(k_value)


def truncate_topk(op: SparseOp, k_value: int | None) -> tuple[SparseOp, float, int]:
    if k_value is None or len(op) <= k_value:
        return op, 0.0, 0
    # Full sort is acceptable here: commutator construction dominates at the
    # active counts encountered in Stage 1.
    ranked = sorted(op.items(), key=lambda item: abs(item[1]), reverse=True)
    kept_items = ranked[:k_value]
    dropped_items = ranked[k_value:]
    dropped_norm_sq = sum(abs(value) ** 2 for _, value in dropped_items)
    return dict(kept_items), float(math.sqrt(dropped_norm_sq)), len(dropped_items)


def topk_lanczos(
    h_terms: list[HamTerm],
    initial: SparseOp,
    *,
    k_value: int | None,
    max_steps: int,
    threshold: float,
    max_active_terms: int,
    wallclock_guard_seconds: float,
) -> tuple[list[float], list[int], list[float], list[int], list[float], int | None, bool, float]:
    wall_start = time.perf_counter()
    norm = sparse_norm(initial)
    if norm <= threshold:
        return [], [], [], [], [], None, False, 0.0
    q = sparse_scaled(initial, 1.0 / norm, threshold)
    q_prev: SparseOp = {}
    basis: list[SparseOp] = [q.copy()]
    b_prev = 0.0
    coefficients: list[float] = []
    term_counts: list[int] = [len(q)]
    step_seconds: list[float] = []
    dropped_counts: list[int] = []
    dropped_norms: list[float] = []
    cap_step: int | None = None
    stopped_by_wallclock_guard = False

    for _ in range(max_steps):
        if time.perf_counter() - wall_start >= wallclock_guard_seconds:
            stopped_by_wallclock_guard = True
            break
        step_start = time.perf_counter()
        work = liouvillian_action(q, h_terms, threshold)
        sparse_add_scaled(work, q_prev, -b_prev, threshold)
        for vec in basis:
            overlap = sparse_dot(vec, work)
            sparse_add_scaled(work, vec, -overlap, threshold)

        work, dropped_norm, dropped_count = truncate_topk(work, k_value)
        b_next = sparse_norm(work)
        if not math.isfinite(b_next) or b_next <= threshold:
            break

        coefficients.append(float(b_next))
        q_prev = q
        q = sparse_scaled(work, 1.0 / b_next, threshold)
        term_counts.append(len(q))
        dropped_counts.append(dropped_count)
        dropped_norms.append(dropped_norm)
        step_seconds.append(time.perf_counter() - step_start)

        if len(q) > max_active_terms:
            cap_step = len(coefficients)
            break
        if time.perf_counter() - wall_start >= wallclock_guard_seconds:
            stopped_by_wallclock_guard = True
            break

        basis.append(q.copy())
        b_prev = b_next

    return (
        coefficients,
        term_counts,
        step_seconds,
        dropped_counts,
        dropped_norms,
        cap_step,
        stopped_by_wallclock_guard,
        time.perf_counter() - wall_start,
    )


def row_for(track: str, n_qubits: int, topology: str, seed: int, k_value: int | None) -> dict:
    threshold = N8_THRESHOLD if n_qubits == 8 else THRESHOLD
    max_steps = N8_MAX_STEPS if n_qubits == 8 else N12_MAX_STEPS
    h_terms = hamiltonian_terms(n_qubits, topology, seed)
    coefficients, term_counts, step_seconds, dropped_counts, dropped_norms, cap_step, stopped, wall = topk_lanczos(
        h_terms,
        {(0, 1): 1.0 + 0.0j},
        k_value=k_value,
        max_steps=max_steps,
        threshold=threshold,
        max_active_terms=ACTIVE_CAP,
        wallclock_guard_seconds=WALLCLOCK_GUARD_SECONDS,
    )
    fit_valid, alpha, gamma, r2, fit_start, fit_end, fit_status = fit_lanczos(coefficients)
    robust = window_robust_summary(coefficients)
    return {
        "track": track,
        "n_qubits": n_qubits,
        "topology": topology,
        "seed": seed,
        "k": k_label(k_value),
        "k_value": k_value,
        "threshold": threshold,
        "max_steps": max_steps,
        "wallclock_guard_seconds": WALLCLOCK_GUARD_SECONDS,
        "stopped_by_wallclock_guard": stopped,
        "wall_seconds": wall,
        "lanczos_count": len(coefficients),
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
        "fit_valid": fit_valid,
        "alpha": alpha if fit_valid else None,
        "gamma": gamma if fit_valid else None,
        "r_squared": r2,
        "fit_window": [fit_start, fit_end],
        "fit_status": fit_status,
        "window_robust": {key: value for key, value in robust.items() if key != "window_rows"},
        "status": "topk_alpha_reported" if fit_valid else f"not_extractable_{fit_status}",
    }


def key_for(row: dict) -> tuple[str, int, str, int, str]:
    return str(row["track"]), int(row["n_qubits"]), str(row["topology"]), int(row["seed"]), str(row["k"])


def load_cache() -> dict[tuple[str, int, str, int, str], dict]:
    rows: dict[tuple[str, int, str, int, str], dict] = {}
    if not CACHE_PATH.exists():
        return rows
    for line in CACHE_PATH.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        row = json.loads(line)
        rows[key_for(row)] = row
    return rows


def append_cache(row: dict) -> None:
    with CACHE_PATH.open("a", encoding="utf-8") as handle:
        handle.write(json.dumps(row, sort_keys=True) + "\n")


def planned_jobs(cache: dict[tuple[str, int, str, int, str], dict]) -> list[tuple[str, int, str, int, int | None]]:
    jobs: list[tuple[str, int, str, int, int | None]] = []
    for topology in TOPOLOGIES:
        for seed in N8_SEEDS:
            key = ("n8_identity_equivalence", 8, topology, seed, "inf")
            if key not in cache:
                jobs.append(("n8_identity_equivalence", 8, topology, seed, None))
    for topology in TOPOLOGIES:
        for seed in N12_SEEDS:
            for k_value in K_VALUES:
                key = ("n12_k_sweep", 12, topology, seed, k_label(k_value))
                if key not in cache:
                    jobs.append(("n12_k_sweep", 12, topology, seed, k_value))
    return jobs


def run_missing(max_new: int | None) -> None:
    cache = load_cache()
    jobs = planned_jobs(cache)
    if max_new is not None:
        jobs = jobs[:max_new]
    for track, n_qubits, topology, seed, k_value in jobs:
        row = row_for(track, n_qubits, topology, seed, k_value)
        append_cache(row)
        print(
            json.dumps(
                {
                    "completed": key_for(row),
                    "alpha": row["alpha"],
                    "fit_valid": row["fit_valid"],
                    "max_terms": row["max_terms"],
                    "max_dropped_count": row["max_dropped_count"],
                    "stopped_by_wallclock_guard": row["stopped_by_wallclock_guard"],
                    "wall_seconds": row["wall_seconds"],
                },
                indent=2,
            ),
            flush=True,
        )


def n8_equivalence(rows: list[dict]) -> list[dict]:
    out = []
    for topology in TOPOLOGIES:
        for seed in N8_SEEDS:
            row = next(
                (
                    item
                    for item in rows
                    if item["track"] == "n8_identity_equivalence"
                    and item["topology"] == topology
                    and item["seed"] == seed
                    and item["k"] == "inf"
                ),
                None,
            )
            if row is None:
                out.append({"topology": topology, "seed": seed, "passed": False, "reason": "missing"})
                continue
            h_terms = hamiltonian_terms(8, topology, seed)
            dense_valid, dense_a, _, dense_r2, dense_count, dense_status = dense_alpha(8, h_terms, max_steps=N8_MAX_STEPS)
            delta = abs(float(dense_a) - float(row["alpha"])) if dense_a is not None and row["alpha"] is not None else None
            passed = bool(dense_valid and row["fit_valid"] and delta is not None and delta <= ALPHA_EQUIVALENCE_TOLERANCE)
            out.append(
                {
                    "topology": topology,
                    "seed": seed,
                    "dense_valid": dense_valid,
                    "dense_alpha": dense_a,
                    "dense_r_squared": dense_r2,
                    "dense_lanczos_count": dense_count,
                    "dense_status": dense_status,
                    "topk_alpha": row["alpha"],
                    "alpha_delta": delta,
                    "passed": passed,
                }
            )
    return out


def n12_references(rows: list[dict]) -> dict[tuple[str, int], dict]:
    refs: dict[tuple[str, int], dict] = {}
    for topology in TOPOLOGIES:
        for seed in N12_SEEDS:
            row = next(
                (
                    item
                    for item in rows
                    if item["track"] == "n12_k_sweep"
                    and item["topology"] == topology
                    and item["seed"] == seed
                    and item["k"] == "inf"
                ),
                None,
            )
            if row is None:
                refs[(topology, seed)] = {"available": False}
                continue
            refs[(topology, seed)] = {
                "available": bool(row["fit_valid"] and row["alpha"] is not None),
                "alpha": row["alpha"],
                "lanczos_count": row["lanczos_count"],
                "stopped_by_wallclock_guard": row["stopped_by_wallclock_guard"],
            }
    return refs


def k_sweep_summary(rows: list[dict]) -> list[dict]:
    refs = n12_references(rows)
    out = []
    for topology in TOPOLOGIES:
        for seed in N12_SEEDS:
            ref = refs[(topology, seed)]
            for k_value in K_VALUES:
                row = next(
                    (
                        item
                        for item in rows
                        if item["track"] == "n12_k_sweep"
                        and item["topology"] == topology
                        and item["seed"] == seed
                        and item["k"] == k_label(k_value)
                    ),
                    None,
                )
                if row is None:
                    out.append({"topology": topology, "seed": seed, "k": k_label(k_value), "status": "missing"})
                    continue
                delta = None
                within = False
                if ref.get("available") and row["alpha"] is not None:
                    delta = abs(float(row["alpha"]) - float(ref["alpha"]))
                    within = delta <= K_STABILITY_ABSOLUTE_TOLERANCE
                out.append(
                    {
                        "topology": topology,
                        "seed": seed,
                        "k": k_label(k_value),
                        "fit_valid": row["fit_valid"],
                        "alpha": row["alpha"],
                        "reference_alpha": ref.get("alpha"),
                        "alpha_delta_from_inf": delta,
                        "within_stability_tolerance": within,
                        "max_terms": row["max_terms"],
                        "max_dropped_count": row["max_dropped_count"],
                        "stopped_by_wallclock_guard": row["stopped_by_wallclock_guard"],
                        "wall_seconds": row["wall_seconds"],
                        "status": row["status"],
                    }
                )
    return out


def certify_k(k_rows: list[dict], n8_rows: list[dict]) -> dict:
    if not all(row.get("passed") for row in n8_rows):
        return {
            "status": "blocked_n8_equivalence_failed_or_incomplete",
            "certified_k": None,
            "meaning": "Top-K identity mode has not reproduced the dense N=8 reference.",
        }
    complete = all(row.get("status") != "missing" for row in k_rows)
    for k_value in [10_000, 100_000, 1_000_000]:
        label = k_label(k_value)
        subset = [row for row in k_rows if row["k"] == label]
        if len(subset) != len(TOPOLOGIES) * len(N12_SEEDS):
            continue
        if all(
            row.get("fit_valid")
            and row.get("within_stability_tolerance")
            and not row.get("stopped_by_wallclock_guard")
            for row in subset
        ):
            return {
                "status": "topk_certified_for_stage2",
                "certified_k": k_value,
                "meaning": "The smallest K passing all N=12 stability rows is certified for the next N=14 ladder probe.",
            }
    return {
        "status": "topk_not_certified" if complete else "topk_validation_incomplete",
        "certified_k": None,
        "meaning": (
            "No finite K has passed the N=12 stability rule for all topologies."
            if complete
            else "N=12 K-sweep rows are still incomplete."
        ),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", action="store_true", help="run missing validation rows before reporting")
    parser.add_argument("--max-new", type=int, default=None, help="maximum number of new rows to run")
    parser.add_argument("--include-rows", action="store_true", help="include full cached row payloads in the report")
    args = parser.parse_args()

    if args.run:
        run_missing(args.max_new)

    rows = list(load_cache().values())
    n8_rows = n8_equivalence(rows)
    k_rows = k_sweep_summary(rows)
    verdict = certify_k(k_rows, n8_rows)
    output = {
        "task": "Phase 10 top-K Pauli truncation",
        "scope": {
            "status": "stage1_5_method_validation",
            "precommitment": {
                "method": "after each Krylov step retain the K largest-magnitude Pauli coefficients",
                "k_values": [k_label(k) for k in K_VALUES],
                "n8_equivalence": "K=inf must reproduce dense N=8 alpha to <= 1e-5",
                "n12_stability": f"finite K must agree with K=inf alpha within {K_STABILITY_ABSOLUTE_TOLERANCE}",
                "decision_rule": "smallest stable K <= 1e6 is certified; otherwise top-K is insufficient for N=14 ladder ensembles",
                "wallclock_guard_seconds": WALLCLOCK_GUARD_SECONDS,
            },
            "cache_path": str(CACHE_PATH),
        },
        "n8_equivalence": n8_rows,
        "n12_k_sweep": k_rows,
        "verdict": verdict,
    }
    if args.include_rows:
        output["rows"] = rows
    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()
