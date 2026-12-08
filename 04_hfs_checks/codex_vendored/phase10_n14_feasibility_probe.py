"""Phase 10 N=14 matrix-free Krylov feasibility probe.

This is a Stage 1 feasibility artifact, not an ensemble result.  It asks
whether the existing sparse Pauli-string Liouvillian Lanczos pipeline can reach
a window-robust alpha fit at N=14 before the active-support cap or wall-clock
guard makes the run unusable.
"""

from __future__ import annotations

import argparse
import ctypes
import json
import math
import os
import time
import tracemalloc
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from phase8_krylov_complexity_topology_observable import fit_lanczos
from phase9_matrix_free_liouvillian_lanczos import (
    HamTerm,
    SparseOp,
    hamiltonian_terms,
    liouvillian_action,
    sparse_add_scaled,
    sparse_dot,
    sparse_lanczos,
    sparse_norm,
    sparse_scaled,
)
from phase9_window_robust_alpha_extraction import ENDS, MIN_WIDTH, R2_THRESHOLD, STARTS


TOPOLOGIES = ["chain", "ring", "ladder"]
N14 = 14
N12 = 12
SEED = 0
THRESHOLD = 1e-10
CURRENT_CAP = 10_000_000
MAX_STEPS = 24
WINDOWS = [(start, end) for start in STARTS for end in ENDS if end - start >= MIN_WIDTH]
CACHE_PATH = Path(__file__).with_suffix(".cache.jsonl")
REFERENCE_ALPHA_TOLERANCE = 1e-5


@dataclass(frozen=True)
class ProfiledRun:
    track: str
    topology: str
    n_qubits: int
    seed: int
    cap: int
    threshold: float
    coefficients: list[float]
    term_counts: list[int]
    step_seconds: list[float]
    step_rss_mb: list[float | None]
    step_tracemalloc_mb: list[float]
    cap_step: int | None
    stopped_by_wallclock_guard: bool
    wall_seconds: float
    peak_tracemalloc_mb: float
    peak_rss_mb: float | None


def windows_available(coefficients: list[float]) -> list[tuple[int, int]]:
    return [(start, end) for start, end in WINDOWS if len(coefficients) >= end]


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
    valid = bool(r2 >= R2_THRESHOLD and 0.05 <= float(alpha) <= 10.0)
    return {
        "window": [start, end],
        "valid": valid,
        "alpha": float(alpha),
        "gamma": float(gamma),
        "r_squared": r2,
        "status": "valid" if valid else "r2_or_alpha_failed",
    }


def window_robust_summary(coefficients: list[float]) -> dict:
    rows = [fit_window(coefficients, start, end) for start, end in WINDOWS]
    valid = [row for row in rows if row["valid"] and row["alpha"] is not None]
    if not valid:
        return {
            "valid_windows": 0,
            "total_windows": len(WINDOWS),
            "alpha_median": None,
            "alpha_mean": None,
            "alpha_window_std": None,
            "alpha_window_sem": None,
            "min_alpha": None,
            "max_alpha": None,
            "median_r_squared": None,
            "max_valid_window_end": None,
            "status": "no_valid_windows",
            "window_rows": rows,
        }
    alphas = [float(row["alpha"]) for row in valid]
    r2s = [float(row["r_squared"]) for row in valid if row["r_squared"] is not None]
    std = float(np.std(alphas, ddof=1)) if len(alphas) > 1 else 0.0
    sem = std / math.sqrt(len(alphas)) if alphas else None
    return {
        "valid_windows": len(valid),
        "total_windows": len(WINDOWS),
        "alpha_median": float(np.median(alphas)),
        "alpha_mean": float(np.mean(alphas)),
        "alpha_window_std": std,
        "alpha_window_sem": sem,
        "min_alpha": float(min(alphas)),
        "max_alpha": float(max(alphas)),
        "median_r_squared": float(np.median(r2s)) if r2s else None,
        "max_valid_window_end": max(int(row["window"][1]) for row in valid),
        "status": "window_robust_alpha_reported",
        "window_rows": rows,
    }


def current_rss_mb() -> float | None:
    if os.name != "nt":
        return None
    try:
        class ProcessMemoryCounters(ctypes.Structure):
            _fields_ = [
                ("cb", ctypes.c_ulong),
                ("PageFaultCount", ctypes.c_ulong),
                ("PeakWorkingSetSize", ctypes.c_size_t),
                ("WorkingSetSize", ctypes.c_size_t),
                ("QuotaPeakPagedPoolUsage", ctypes.c_size_t),
                ("QuotaPagedPoolUsage", ctypes.c_size_t),
                ("QuotaPeakNonPagedPoolUsage", ctypes.c_size_t),
                ("QuotaNonPagedPoolUsage", ctypes.c_size_t),
                ("PagefileUsage", ctypes.c_size_t),
                ("PeakPagefileUsage", ctypes.c_size_t),
            ]

        counters = ProcessMemoryCounters()
        counters.cb = ctypes.sizeof(ProcessMemoryCounters)
        handle = ctypes.windll.kernel32.GetCurrentProcess()
        psapi = ctypes.WinDLL("Psapi.dll")
        ok = psapi.GetProcessMemoryInfo(
            handle,
            ctypes.byref(counters),
            ctypes.sizeof(counters),
        )
        if not ok:
            return None
        return float(counters.WorkingSetSize) / (1024.0 * 1024.0)
    except Exception:
        return None


def profiled_sparse_lanczos(
    h_terms: list[HamTerm],
    initial: SparseOp,
    *,
    max_steps: int,
    threshold: float,
    max_active_terms: int,
    wallclock_guard_seconds: float | None,
) -> tuple[list[float], list[int], list[float], list[float | None], list[float], int | None, bool, float, float, float | None]:
    tracemalloc.start()
    wall_start = time.perf_counter()
    stopped_by_wallclock_guard = False
    try:
        norm = sparse_norm(initial)
        if norm <= threshold:
            current, peak = tracemalloc.get_traced_memory()
            return [], [], [], [], [], None, False, 0.0, float(peak) / (1024.0 * 1024.0), current_rss_mb()
        q = sparse_scaled(initial, 1.0 / norm, threshold)
        q_prev: SparseOp = {}
        basis: list[SparseOp] = [q.copy()]
        b_prev = 0.0
        coefficients: list[float] = []
        term_counts: list[int] = [len(q)]
        step_seconds: list[float] = []
        step_rss_mb: list[float | None] = [current_rss_mb()]
        current, _ = tracemalloc.get_traced_memory()
        step_tracemalloc_mb: list[float] = [float(current) / (1024.0 * 1024.0)]
        cap_step: int | None = None
        peak_rss = step_rss_mb[-1]

        for _ in range(max_steps):
            if wallclock_guard_seconds is not None and time.perf_counter() - wall_start > wallclock_guard_seconds:
                stopped_by_wallclock_guard = True
                break
            step_start = time.perf_counter()
            work = liouvillian_action(q, h_terms, threshold)
            sparse_add_scaled(work, q_prev, -b_prev, threshold)
            for vec in basis:
                overlap = sparse_dot(vec, work)
                sparse_add_scaled(work, vec, -overlap, threshold)
            b_next = sparse_norm(work)
            if not math.isfinite(b_next) or b_next <= threshold:
                break

            coefficients.append(float(b_next))
            q_prev = q
            q = sparse_scaled(work, 1.0 / b_next, threshold)
            term_counts.append(len(q))
            step_seconds.append(time.perf_counter() - step_start)
            rss = current_rss_mb()
            step_rss_mb.append(rss)
            if rss is not None:
                peak_rss = rss if peak_rss is None else max(peak_rss, rss)
            current, _ = tracemalloc.get_traced_memory()
            step_tracemalloc_mb.append(float(current) / (1024.0 * 1024.0))

            if len(q) > max_active_terms:
                cap_step = len(coefficients)
                break

            basis.append(q.copy())
            b_prev = b_next

        wall_seconds = time.perf_counter() - wall_start
        _, peak = tracemalloc.get_traced_memory()
        return (
            coefficients,
            term_counts,
            step_seconds,
            step_rss_mb,
            step_tracemalloc_mb,
            cap_step,
            stopped_by_wallclock_guard,
            wall_seconds,
            float(peak) / (1024.0 * 1024.0),
            peak_rss,
        )
    finally:
        tracemalloc.stop()


def run_profile(
    *,
    track: str,
    topology: str,
    n_qubits: int,
    seed: int,
    cap: int,
    wallclock_guard_seconds: float | None,
) -> dict:
    h_terms = hamiltonian_terms(n_qubits, topology, seed)
    result = profiled_sparse_lanczos(
        h_terms,
        {(0, 1): 1.0 + 0.0j},
        max_steps=MAX_STEPS,
        threshold=THRESHOLD,
        max_active_terms=cap,
        wallclock_guard_seconds=wallclock_guard_seconds,
    )
    run = ProfiledRun(
        track=track,
        topology=topology,
        n_qubits=n_qubits,
        seed=seed,
        cap=cap,
        threshold=THRESHOLD,
        coefficients=result[0],
        term_counts=result[1],
        step_seconds=result[2],
        step_rss_mb=result[3],
        step_tracemalloc_mb=result[4],
        cap_step=result[5],
        stopped_by_wallclock_guard=result[6],
        wall_seconds=result[7],
        peak_tracemalloc_mb=result[8],
        peak_rss_mb=result[9],
    )
    return serialize_profile(run)


def cap_phase(cap_step: int | None, valid_window_end: int | None, stopped_by_wallclock_guard: bool) -> str:
    if stopped_by_wallclock_guard:
        return "wallclock_guard_before_completion"
    if cap_step is None:
        return "no_cap_hit"
    if valid_window_end is None:
        return "cap_hit_before_valid_window"
    if cap_step < valid_window_end:
        return "cap_hit_before_or_during_valid_window"
    return "cap_hit_after_valid_window"


def serialize_profile(run: ProfiledRun) -> dict:
    auto_valid, auto_alpha, auto_gamma, auto_r2, fit_start, fit_end, auto_status = fit_lanczos(run.coefficients)
    robust = window_robust_summary(run.coefficients)
    valid_window_end = robust["max_valid_window_end"]
    phase = cap_phase(run.cap_step, valid_window_end, run.stopped_by_wallclock_guard)
    fit_reached_before_cap = bool(
        robust["valid_windows"] > 0
        and (run.cap_step is None or (valid_window_end is not None and run.cap_step >= valid_window_end))
    )
    practical_full_probe = bool(
        fit_reached_before_cap
        and not run.stopped_by_wallclock_guard
        and phase in {"no_cap_hit", "cap_hit_after_valid_window"}
    )
    prefix = f"n{run.n_qubits}"
    if practical_full_probe:
        status = f"{prefix}_practical_full_probe_complete"
    elif fit_reached_before_cap and run.stopped_by_wallclock_guard:
        status = f"{prefix}_fit_reached_but_wallclock_blocked_full_probe"
    elif fit_reached_before_cap:
        status = f"{prefix}_fit_reached_with_cap_warning"
    else:
        status = f"{prefix}_not_feasible_single_seed_{phase}"
    return {
        "track": run.track,
        "topology": run.topology,
        "n_qubits": run.n_qubits,
        "seed": run.seed,
        "cap": run.cap,
        "threshold": run.threshold,
        "max_steps": MAX_STEPS,
        "coefficients": run.coefficients,
        "lanczos_count": len(run.coefficients),
        "term_counts": run.term_counts,
        "max_terms": max(run.term_counts, default=0),
        "final_terms": run.term_counts[-1] if run.term_counts else 0,
        "step_seconds": run.step_seconds,
        "mean_wall_seconds_per_step": float(np.mean(run.step_seconds)) if run.step_seconds else None,
        "max_wall_seconds_per_step": max(run.step_seconds) if run.step_seconds else None,
        "wall_seconds": run.wall_seconds,
        "step_rss_mb": run.step_rss_mb,
        "step_tracemalloc_mb": run.step_tracemalloc_mb,
        "peak_rss_mb": run.peak_rss_mb,
        "peak_tracemalloc_mb": run.peak_tracemalloc_mb,
        "cap_hit": run.cap_step is not None,
        "cap_step": run.cap_step,
        "cap_phase": phase,
        "stopped_by_wallclock_guard": run.stopped_by_wallclock_guard,
        "auto_fit": {
            "fit_valid": auto_valid,
            "alpha": auto_alpha if auto_valid else None,
            "gamma": auto_gamma if auto_valid else None,
            "r_squared": auto_r2,
            "fit_start": fit_start,
            "fit_end": fit_end,
            "status": auto_status,
        },
        "window_robust": {key: value for key, value in robust.items() if key != "window_rows"},
        "window_rows": robust["window_rows"],
        "fit_reached_before_cap": fit_reached_before_cap,
        "practical_full_probe_complete": practical_full_probe,
        "feasible_before_cap_or_guard": practical_full_probe,
        "status": status,
    }


def cache_key(row: dict) -> tuple[str, str, int, int, int]:
    return (
        str(row["track"]),
        str(row["topology"]),
        int(row["n_qubits"]),
        int(row["seed"]),
        int(row["cap"]),
    )


def load_cache() -> dict[tuple[str, str, int, int, int], dict]:
    rows: dict[tuple[str, str, int, int, int], dict] = {}
    if not CACHE_PATH.exists():
        return rows
    for line in CACHE_PATH.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        row = json.loads(line)
        rows[cache_key(row)] = row
    return rows


def append_cache(row: dict) -> None:
    with CACHE_PATH.open("a", encoding="utf-8") as handle:
        handle.write(json.dumps(row, sort_keys=True) + "\n")


def jobs_for(cache: dict[tuple[str, str, int, int, int], dict]) -> list[tuple[str, str, int]]:
    jobs: list[tuple[str, str, int]] = []
    for topology in TOPOLOGIES:
        key = ("n14_single_seed_probe", topology, N14, SEED, CURRENT_CAP)
        if key not in cache:
            jobs.append(("n14_single_seed_probe", topology, N14))
    for topology in TOPOLOGIES:
        key = ("n12_equivalence_rerun", topology, N12, SEED, CURRENT_CAP)
        cached = cache.get(key)
        if cached is None:
            jobs.append(("n12_equivalence_rerun", topology, N12))
    return jobs


def run_missing(max_new: int | None, wallclock_guard_seconds: float | None) -> None:
    cache = load_cache()
    jobs = jobs_for(cache)
    if max_new is not None:
        jobs = jobs[:max_new]
    for track, topology, n_qubits in jobs:
        row = run_profile(
            track=track,
            topology=topology,
            n_qubits=n_qubits,
            seed=SEED,
            cap=CURRENT_CAP,
            wallclock_guard_seconds=wallclock_guard_seconds,
        )
        append_cache(row)
        print(
            json.dumps(
                {
                    "completed": cache_key(row),
                    "status": row["status"],
                    "valid_windows": row["window_robust"]["valid_windows"],
                    "max_terms": row["max_terms"],
                    "wall_seconds": row["wall_seconds"],
                    "cap_phase": row["cap_phase"],
                },
                indent=2,
            ),
            flush=True,
        )


def n12_equivalence(rows: list[dict]) -> list[dict]:
    out = []
    for topology in TOPOLOGIES:
        profiled = next(
            (
                row
                for row in rows
                if row["track"] == "n12_equivalence_rerun"
                and row["topology"] == topology
                and row["n_qubits"] == N12
            ),
            None,
        )
        if profiled is None:
            out.append({"topology": topology, "passed": False, "reason": "missing_profiled_rerun"})
            continue
        completed_steps = max(1, int(profiled["lanczos_count"]))
        reference_coefficients, reference_max_terms, _, reference_hit_cap = sparse_lanczos(
            hamiltonian_terms(N12, topology, SEED),
            {(0, 1): 1.0 + 0.0j},
            max_steps=completed_steps,
            threshold=THRESHOLD,
            max_active_terms=CURRENT_CAP,
        )
        ref_valid, ref_alpha, ref_gamma, ref_r2, ref_start, ref_end, ref_status = fit_lanczos(reference_coefficients)
        profiled_alpha = profiled["auto_fit"]["alpha"]
        delta = (
            abs(float(profiled_alpha) - float(ref_alpha))
            if profiled_alpha is not None and ref_alpha is not None
            else None
        )
        passed = bool(
            ref_valid
            and profiled["auto_fit"]["fit_valid"]
            and delta is not None
            and delta <= REFERENCE_ALPHA_TOLERANCE
        )
        out.append(
            {
                "topology": topology,
                "compared_lanczos_steps": completed_steps,
                "profiled_stopped_by_wallclock_guard": profiled.get("stopped_by_wallclock_guard", False),
                "reference_fit_valid": ref_valid,
                "reference_alpha": ref_alpha,
                "reference_gamma": ref_gamma if ref_valid else None,
                "reference_r_squared": ref_r2,
                "reference_fit_window": [ref_start, ref_end],
                "reference_lanczos_count": len(reference_coefficients),
                "reference_max_terms": reference_max_terms,
                "reference_hit_cap": reference_hit_cap,
                "reference_status": ref_status,
                "profiled_fit_valid": profiled["auto_fit"]["fit_valid"],
                "profiled_alpha": profiled_alpha,
                "alpha_delta": delta,
                "passed": passed,
                "tolerance": REFERENCE_ALPHA_TOLERANCE,
            }
        )
    return out


def feasibility_table(rows: list[dict]) -> list[dict]:
    out = []
    for topology in TOPOLOGIES:
        row = next(
            (
                item
                for item in rows
                if item["track"] == "n14_single_seed_probe"
                and item["topology"] == topology
                and item["n_qubits"] == N14
            ),
            None,
        )
        if row is None:
            out.append(
                {
                    "topology": topology,
                    "n_qubits": N14,
                    "row_present": False,
                    "feasible_before_cap_or_guard": False,
                    "reason": "not_run_yet",
                }
            )
            continue
        valid_window_end = row["window_robust"].get("max_valid_window_end")
        fit_reached = row.get("fit_reached_before_cap")
        if fit_reached is None:
            fit_reached = bool(
                row["window_robust"].get("valid_windows", 0) > 0
                and (
                    row.get("cap_step") is None
                    or (valid_window_end is not None and int(row["cap_step"]) >= int(valid_window_end))
                )
            )
        practical = row.get("practical_full_probe_complete")
        if practical is None:
            practical = bool(
                fit_reached
                and not row.get("stopped_by_wallclock_guard", False)
                and row["cap_phase"] in {"no_cap_hit", "cap_hit_after_valid_window"}
            )
        out.append(
            {
                "topology": topology,
                "n_qubits": N14,
                "row_present": True,
                "feasible_before_cap_or_guard": practical,
                "fit_reached_before_cap": fit_reached,
                "practical_full_probe_complete": practical,
                "cap_phase": row["cap_phase"],
                "valid_windows": row["window_robust"]["valid_windows"],
                "alpha_median": row["window_robust"]["alpha_median"],
                "auto_alpha": row["auto_fit"]["alpha"],
                "lanczos_count": row["lanczos_count"],
                "max_terms": row["max_terms"],
                "peak_rss_mb": row["peak_rss_mb"],
                "peak_tracemalloc_mb": row["peak_tracemalloc_mb"],
                "wall_seconds": row["wall_seconds"],
                "mean_wall_seconds_per_step": row["mean_wall_seconds_per_step"],
                "status": row["status"],
            }
        )
    return out


def decide(feasibility: list[dict], equivalence: list[dict]) -> dict:
    if not all(row["passed"] for row in equivalence):
        return {
            "status": "stage1_blocked_n12_equivalence_failed_or_incomplete",
            "meaning": "The N=14-capable profiler has not reproduced the N=12 sparse reference; no N=14 feasibility conclusion is allowed.",
            "next_stage": "debug_profiler_equivalence_before_stage1_decision",
        }
    present = [row for row in feasibility if row["row_present"]]
    if len(present) < len(TOPOLOGIES):
        return {
            "status": "stage1_incomplete",
            "meaning": "At least one N=14 topology has not been run yet.",
            "next_stage": "resume_phase10_n14_feasibility_probe_until_all_three_topologies_are_present",
        }
    practical = {row["topology"]: bool(row["practical_full_probe_complete"]) for row in present}
    fit_reached = {row["topology"]: bool(row["fit_reached_before_cap"]) for row in present}
    if all(practical.values()):
        return {
            "status": "stage1_all_topologies_feasible_current_cap",
            "meaning": "N=14 chain, ring, and ladder all reach a window-robust fit before the current support cap or wall-clock guard.",
            "next_stage": "stage2_n14_window_robust_ensembles",
        }
    if fit_reached.get("chain") and fit_reached.get("ring") and fit_reached.get("ladder") and not all(practical.values()):
        return {
            "status": "stage1_fit_reached_but_not_practically_ensemble_ready",
            "meaning": "All N=14 topologies reach a valid window before the support cap, but at least one row is too slow or incomplete under the wall-clock guard for ensemble work.",
            "next_stage": "stage1_5_truncation_method_upgrade",
        }
    if practical.get("chain") and practical.get("ring") and not practical.get("ladder"):
        return {
            "status": "stage1_chain_ring_feasible_ladder_blocked",
            "meaning": "N=14 chain and ring are feasible but ladder is not; better truncation is required before any N=14 ensembles.",
            "next_stage": "stage1_5_truncation_method_upgrade",
        }
    return {
        "status": "stage1_existing_pipeline_not_n14_feasible",
        "meaning": "The existing matrix-free pipeline does not make the required N=14 probes feasible under the declared cap and guard.",
        "next_stage": "stage1_5_truncation_method_upgrade_or_close_path_b_if_upgrade_fails",
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", action="store_true", help="run missing probe rows before reporting")
    parser.add_argument("--max-new", type=int, default=None, help="maximum number of new rows to compute")
    parser.add_argument(
        "--wallclock-guard-seconds",
        type=float,
        default=None,
        help="optional per-row wall-clock guard; omitted means run until cap or max steps",
    )
    args = parser.parse_args()

    if args.run:
        run_missing(args.max_new, args.wallclock_guard_seconds)

    rows = list(load_cache().values())
    feasibility = feasibility_table(rows)
    equivalence = n12_equivalence(rows)
    output = {
        "task": "Phase 10 N=14 feasibility probe",
        "scope": {
            "status": "path_b_stage1_feasibility_not_ensemble",
            "precommitments": {
                "window_robust_alpha": "All alpha extraction reports the Phase 9 pre-declared window family; feasibility requires a valid window before cap or wall-clock guard.",
                "chaos_gate": "Stage 1 reuses the certified symmetry-broken mixed-field Hamiltonian family; full N=14 ensembles must re-run chaos certification per topology/seed.",
                "blind_tests": "Any later functional law fit still requires fresh blind tests.",
                "stopping_rule_stage4": "If large-N work fails to produce a quantitative law, close Path B with the qualitative claim rather than inventing Stage 5 post-hoc.",
                "stopping_rule_feasibility": "If N=14 ladder cannot reach fit-valid even after truncation upgrades, Path B closes or pivots to experimental/continuum methods.",
            },
            "n14_cap": CURRENT_CAP,
            "threshold": THRESHOLD,
            "max_steps": MAX_STEPS,
            "cache_path": str(CACHE_PATH),
        },
        "feasibility_table": feasibility,
        "n12_equivalence": equivalence,
        "verdict": decide(feasibility, equivalence),
        "rows": rows,
    }
    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()
