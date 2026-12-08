"""Phase 8 certified regularized OTOC rerun.

This artifact reruns the regularized OTOC analysis under the calibrated chaos
pre-gate.  It reports a slope only when the Hamiltonian first passes the
sector-aware level-spacing + ensemble-SFF certificate.

Pre-commitment:

1. Symmetry-broken mixed-field chains/ladders should certify most reliably.
2. Uniform symmetric topologies require sector projection; if no sector-safe
   local operator is available, the OTOC row remains not_extractable.
3. Null hypothesis: after certification, no stable topology-dependent c-pattern
   survives; any surviving pattern is exploratory until repeated at larger N.
4. Rejected rows are explicit and report lambda_L = not_extractable.
"""

from __future__ import annotations

import itertools
import json
import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np


I2 = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.array([[1, 0], [0, -1]], dtype=complex)

POISSON_R = 0.386294
GOE_R = 0.5307


@dataclass(frozen=True)
class Certificate:
    passed: bool
    mean_r: float | None
    sff_distance_to_goe: float | None
    sff_distance_to_poisson: float | None
    sector_label: str
    sector_dim: int
    reason: str
    basis: np.ndarray | None


@dataclass(frozen=True)
class OtocResult:
    label: str
    topology: str
    hamiltonian_kind: str
    beta: float
    certified: bool
    lambda_l: float | None
    bound_ratio: float | None
    r_squared: float | None
    fit_points: int
    status: str
    reason: str


def kron_all(ops: list[np.ndarray]) -> np.ndarray:
    out = ops[0]
    for op in ops[1:]:
        out = np.kron(out, op)
    return out


def site_ops(n_qubits: int) -> tuple[list[np.ndarray], list[np.ndarray], list[np.ndarray]]:
    xs = []
    ys = []
    zs = []
    for site in range(n_qubits):
        xs.append(kron_all([X if idx == site else I2 for idx in range(n_qubits)]))
        ys.append(kron_all([Y if idx == site else I2 for idx in range(n_qubits)]))
        zs.append(kron_all([Z if idx == site else I2 for idx in range(n_qubits)]))
    return xs, ys, zs


def edges_for_topology(topology: str, n_qubits: int) -> list[tuple[int, int]]:
    if topology == "chain":
        return [(idx, idx + 1) for idx in range(n_qubits - 1)]
    if topology == "ring":
        return [(idx, (idx + 1) % n_qubits) for idx in range(n_qubits)]
    if topology == "ladder":
        if n_qubits % 2:
            raise ValueError("ladder requires even N")
        half = n_qubits // 2
        edges = []
        for idx in range(half - 1):
            edges.append((idx, idx + 1))
            edges.append((half + idx, half + idx + 1))
        for idx in range(half):
            edges.append((idx, half + idx))
        return edges
    raise ValueError(f"unknown topology {topology}")


def reflection_mapping(topology: str, n_qubits: int) -> list[int]:
    if topology in {"chain", "ring"}:
        return [reverse_bits(idx, n_qubits) for idx in range(2**n_qubits)]
    if topology == "ladder":
        half = n_qubits // 2
        mapping = []
        for state in range(2**n_qubits):
            out = 0
            for site in range(n_qubits):
                bit = (state >> site) & 1
                if site < half:
                    target = half - 1 - site
                else:
                    target = half + (n_qubits - 1 - site)
                out |= bit << target
            mapping.append(out)
        return mapping
    raise ValueError(f"unknown topology {topology}")


def reverse_bits(value: int, n_qubits: int) -> int:
    out = 0
    for idx in range(n_qubits):
        if value & (1 << idx):
            out |= 1 << (n_qubits - 1 - idx)
    return out


def permutation_matrix(mapping: list[int]) -> np.ndarray:
    dim = len(mapping)
    mat = np.zeros((dim, dim), dtype=complex)
    for src, dst in enumerate(mapping):
        mat[dst, src] = 1.0
    return mat


def symmetry_ops(topology: str, n_qubits: int, names: list[str]) -> list[tuple[str, np.ndarray]]:
    dim = 2**n_qubits
    out = []
    for name in names:
        if name == "reflection":
            out.append((name, permutation_matrix(reflection_mapping(topology, n_qubits))))
        elif name == "spin_flip_x":
            out.append((name, permutation_matrix([idx ^ (dim - 1) for idx in range(dim)])))
        else:
            raise ValueError(f"unknown symmetry {name}")
    return out


def sector_bases(dim: int, symmetries: list[tuple[str, np.ndarray]]) -> list[tuple[str, np.ndarray]]:
    if not symmetries:
        return [("full", np.eye(dim, dtype=complex))]
    identity = np.eye(dim, dtype=complex)
    sectors = []
    for signs in itertools.product([1, -1], repeat=len(symmetries)):
        projector = identity.copy()
        labels = []
        for sign, (name, op) in zip(signs, symmetries):
            projector = projector @ ((identity + sign * op) / 2.0)
            labels.append(f"{name}_{'plus' if sign == 1 else 'minus'}")
        projector = (projector + projector.conj().T) / 2.0
        vals, vecs = np.linalg.eigh(projector)
        keep = vals > 0.5
        if int(np.sum(keep)) >= 8:
            sectors.append(("+".join(labels), vecs[:, keep]))
    return sectors


def build_hamiltonian(
    n_qubits: int,
    topology: str,
    kind: str,
    rng: np.random.Generator,
) -> np.ndarray:
    xs, ys, zs = site_ops(n_qubits)
    dim = 2**n_qubits
    hamiltonian = np.zeros((dim, dim), dtype=complex)
    edges = edges_for_topology(topology, n_qubits)
    if kind in {"uniform_mixed_field", "symmetry_broken_mixed_field"}:
        for i, j in edges:
            hamiltonian += -1.0 * (zs[i] @ zs[j])
        random_z = 0.19 * rng.normal(size=n_qubits) if kind == "symmetry_broken_mixed_field" else np.zeros(n_qubits)
        for idx in range(n_qubits):
            hamiltonian += -0.9 * xs[idx] - (0.7 + random_z[idx]) * zs[idx]
    elif kind == "xx_integrable":
        for i, j in edges:
            hamiltonian += xs[i] @ xs[j] + ys[i] @ ys[j]
    else:
        raise ValueError(f"unknown kind {kind}")
    return (hamiltonian + hamiltonian.conj().T) / 2.0


def spacing_ratios(energies: np.ndarray) -> list[float]:
    values = np.array(sorted(float(value) for value in energies), dtype=float)
    if len(values) < 8:
        return []
    trimmed = values[max(1, len(values) // 10) : max(2, len(values) - len(values) // 10)]
    raw = np.diff(trimmed)
    if len(raw) < 4:
        return []
    scale = float(np.mean(np.abs(raw)))
    if scale <= 1e-14 or float(np.mean(raw < 1e-8 * scale)) > 0.02:
        return []
    spacings = raw[raw > 1e-8 * scale]
    ratios = []
    for idx in range(1, len(spacings)):
        lo = min(spacings[idx], spacings[idx - 1])
        hi = max(spacings[idx], spacings[idx - 1])
        if hi > 0:
            ratios.append(float(lo / hi))
    return ratios


def unfolded_spectrum(energies: np.ndarray) -> np.ndarray:
    values = np.array(sorted(float(value) for value in energies), dtype=float)
    std = float(np.std(values))
    if std <= 1e-14:
        return values * 0.0
    return (values - float(np.mean(values))) / std


def sff_curve(levels: np.ndarray, times: np.ndarray) -> np.ndarray:
    dim = len(levels)
    return np.array(
        [float(abs(np.sum(np.exp(-1j * levels * time))) ** 2 / (dim**2)) for time in times],
        dtype=float,
    )


def goe_random_matrix(dim: int, rng: np.random.Generator) -> np.ndarray:
    mat = rng.normal(size=(dim, dim))
    return ((mat + mat.T) / math.sqrt(2.0 * dim)).astype(complex)


def reference_sff(dim: int, times: np.ndarray, rng: np.random.Generator, samples: int = 10) -> tuple[np.ndarray, np.ndarray]:
    goe_curves = []
    poisson_curves = []
    for _ in range(samples):
        goe_curves.append(sff_curve(unfolded_spectrum(np.linalg.eigvalsh(goe_random_matrix(dim, rng))), times))
        levels = np.cumsum(rng.exponential(scale=1.0, size=dim))
        poisson_curves.append(sff_curve(unfolded_spectrum(levels), times))
    return np.mean(goe_curves, axis=0), np.mean(poisson_curves, axis=0)


def sff_distances(energies: np.ndarray, times: np.ndarray, goe_ref: np.ndarray, poisson_ref: np.ndarray) -> tuple[float | None, float | None]:
    if float(np.max(energies) - np.min(energies)) <= 1e-12:
        return None, None
    curve = sff_curve(unfolded_spectrum(energies), times)
    obs = np.log(curve[1:] + 1e-12)
    goe = np.log(goe_ref[1:] + 1e-12)
    pois = np.log(poisson_ref[1:] + 1e-12)
    return float(np.sqrt(np.mean((obs - goe) ** 2))), float(np.sqrt(np.mean((obs - pois) ** 2)))


def certify(
    hamiltonian: np.ndarray,
    topology: str,
    n_qubits: int,
    symmetry_names: list[str],
    sff_times: np.ndarray,
    goe_ref: np.ndarray,
    poisson_ref: np.ndarray,
) -> Certificate:
    dim = hamiltonian.shape[0]
    sectors = sector_bases(dim, symmetry_ops(topology, n_qubits, symmetry_names))
    best: tuple[float, str, np.ndarray, np.ndarray] | None = None
    for label, basis in sectors:
        h_sector = basis.conj().T @ hamiltonian @ basis
        h_sector = (h_sector + h_sector.conj().T) / 2.0
        energies = np.linalg.eigvalsh(h_sector)
        ratios = spacing_ratios(energies)
        if not ratios:
            continue
        mean_r = float(np.mean(ratios))
        if best is None or abs(mean_r - GOE_R) < abs(best[0] - GOE_R):
            best = (mean_r, label, basis, energies)

    if best is None:
        return Certificate(False, None, None, None, "none", 0, "no_usable_sector_spacing", None)

    mean_r, label, basis, energies = best
    in_band = 0.50 <= mean_r <= 0.58
    d_goe, d_pois = sff_distances(energies, sff_times, goe_ref, poisson_ref)
    sff_pass = d_goe is not None and d_pois is not None and d_goe < d_pois
    passed = in_band and sff_pass
    if not in_band:
        reason = "gate_failed_r_outside_conservative_goe_band"
    elif not sff_pass:
        reason = "gate_failed_sff_not_goe"
    else:
        reason = "certified"
    return Certificate(passed, mean_r, d_goe, d_pois, label, basis.shape[1], reason, basis if passed else None)


def symmetry_adapted_operator(
    operator: np.ndarray,
    topology: str,
    n_qubits: int,
    symmetry_names: list[str],
) -> np.ndarray:
    adapted = operator.copy()
    for _, sym in symmetry_ops(topology, n_qubits, symmetry_names):
        adapted = (adapted + sym.conj().T @ adapted @ sym) / 2.0
    return (adapted + adapted.conj().T) / 2.0


def thermal_quarter_weights(energies: np.ndarray, beta: float) -> np.ndarray:
    shifted = energies - float(np.min(energies))
    raw = np.exp(-beta * shifted)
    weights = raw / np.sum(raw)
    return weights ** 0.25


def regularized_curve(
    hamiltonian: np.ndarray,
    w_op: np.ndarray,
    v_op: np.ndarray,
    beta: float,
    times: np.ndarray,
) -> list[float]:
    energies, eigenvectors = np.linalg.eigh(hamiltonian)
    y = thermal_quarter_weights(energies, beta)
    w_energy = eigenvectors.conj().T @ w_op @ eigenvectors
    v_energy = eigenvectors.conj().T @ v_op @ eigenvectors
    values = []
    for time in times:
        phase = np.exp(1j * (energies[:, None] - energies[None, :]) * time)
        w_t = phase * w_energy
        ywty = y[:, None] * w_t * y[None, :]
        f_reg = np.trace(ywty @ v_energy @ ywty @ v_energy)
        values.append(max(0.0, 2.0 * (1.0 - float(np.real(f_reg)))))
    return values


def fit_curve(values_in: list[float], times: np.ndarray, beta: float) -> tuple[float | None, float | None, float | None, int, str]:
    shifted = np.maximum(np.array(values_in, dtype=float) - float(values_in[0]), 0.0)
    c_sat = float(np.max(shifted))
    if c_sat <= 1e-10:
        return None, None, None, 0, "no_growth"
    candidates = [idx for idx, value in enumerate(shifted) if 1e-8 < value <= 0.30 * c_sat]
    best: tuple[float, float, list[int]] | None = None
    for start_pos in range(0, max(0, len(candidates) - 4)):
        block = [candidates[start_pos]]
        for idx in candidates[start_pos + 1 :]:
            if idx == block[-1] + 1:
                block.append(idx)
            else:
                break
        if len(block) < 5:
            continue
        x = times[block]
        y = np.log(shifted[block])
        design = np.vstack([x, np.ones_like(x)]).T
        slope, intercept = np.linalg.lstsq(design, y, rcond=None)[0]
        predicted = slope * x + intercept
        ss_res = float(np.sum((y - predicted) ** 2))
        ss_tot = float(np.sum((y - np.mean(y)) ** 2))
        r_squared = 1.0 - ss_res / ss_tot if ss_tot > 0 else 0.0
        if best is None or r_squared > best[0]:
            best = (float(r_squared), float(slope), block)
    if best is None:
        return None, None, None, len(candidates), "no_certified_fit_window"
    r_squared, slope, block = best
    if slope <= 0:
        return None, None, r_squared, len(block), "nonpositive_growth"
    if r_squared < 0.95:
        return None, None, r_squared, len(block), "fit_not_linear_enough"
    bound_ratio = slope / (2.0 * math.pi / beta)
    return slope, bound_ratio, r_squared, len(block), "lambda_fit_reported"


def evaluate_row(
    label: str,
    topology: str,
    kind: str,
    n_qubits: int,
    beta: float,
    symmetry_names: list[str],
    sff_times: np.ndarray,
    goe_ref: np.ndarray,
    poisson_ref: np.ndarray,
    rng: np.random.Generator,
) -> OtocResult:
    hamiltonian = build_hamiltonian(n_qubits, topology, kind, rng)
    certificate = certify(hamiltonian, topology, n_qubits, symmetry_names, sff_times, goe_ref, poisson_ref)
    if not certificate.passed or certificate.basis is None:
        return OtocResult(label, topology, kind, beta, False, None, None, None, 0, "not_extractable", certificate.reason)

    _, _, zs = site_ops(n_qubits)
    w_full = symmetry_adapted_operator(zs[0], topology, n_qubits, symmetry_names)
    v_site = n_qubits - 1 if topology != "ladder" else n_qubits // 2 - 1
    v_full = symmetry_adapted_operator(zs[v_site], topology, n_qubits, symmetry_names)
    basis = certificate.basis
    h_sector = basis.conj().T @ hamiltonian @ basis
    w_sector = basis.conj().T @ w_full @ basis
    v_sector = basis.conj().T @ v_full @ basis
    curve = regularized_curve(h_sector, w_sector, v_sector, beta, np.linspace(0.0, 5.0, 21))
    slope, ratio, r2, points, status = fit_curve(curve, np.linspace(0.0, 5.0, 21), beta)
    return OtocResult(label, topology, kind, beta, True, slope, ratio, r2, points, status, certificate.reason)


def result_dict(row: OtocResult) -> dict:
    return {
        "label": row.label,
        "topology": row.topology,
        "hamiltonian_kind": row.hamiltonian_kind,
        "beta": row.beta,
        "certified": bool(row.certified),
        "lambda_l": row.lambda_l,
        "bound_ratio": row.bound_ratio,
        "r_squared": row.r_squared,
        "fit_points": row.fit_points,
        "status": row.status,
        "reason": row.reason,
    }


def write_svg(path: Path, rows: list[OtocResult]) -> None:
    width = 740
    height = 380
    margin = 58
    values = [row for row in rows if row.bound_ratio is not None]
    if not values:
        path.write_text("<svg xmlns=\"http://www.w3.org/2000/svg\"/>", encoding="utf-8")
        return
    max_y = max(1.0, max(float(row.bound_ratio) for row in values))

    def point(idx: int, ratio: float) -> tuple[float, float]:
        x = margin + (width - 2 * margin) * idx / max(1, len(values) - 1)
        y = height - margin - (height - 2 * margin) * ratio / max_y
        return x, y

    parts = []
    for idx, row in enumerate(values):
        x, y = point(idx, float(row.bound_ratio))
        parts.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="6" fill="#0f6bff"/>')
        parts.append(f'<text x="{x:.2f}" y="{height - 28}" text-anchor="middle" font-family="Arial" font-size="10" transform="rotate(-35 {x:.2f} {height - 28})">{row.label}</text>')
    y_bound = height - margin - (height - 2 * margin) / max_y
    svg = f"""<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">
  <rect width="100%" height="100%" fill="white"/>
  <line x1="{margin}" y1="{height - margin}" x2="{width - margin}" y2="{height - margin}" stroke="#222"/>
  <line x1="{margin}" y1="{margin}" x2="{margin}" y2="{height - margin}" stroke="#222"/>
  <line x1="{margin}" y1="{y_bound}" x2="{width - margin}" y2="{y_bound}" stroke="#aa3333" stroke-dasharray="8 5"/>
  {' '.join(parts)}
  <text x="{width / 2}" y="28" text-anchor="middle" font-family="Arial" font-size="18">Certified regularized OTOC ratios</text>
  <text x="{width - 190}" y="{y_bound - 8}" font-family="Arial" font-size="13" fill="#aa3333">MSS ratio = 1</text>
</svg>
"""
    path.write_text(svg, encoding="utf-8")


def main() -> None:
    n_qubits = 8
    beta = 0.5
    rng = np.random.default_rng(20260507)
    sff_times = np.linspace(0.0, 60.0, 121)
    goe_ref, poisson_ref = reference_sff(2**n_qubits, sff_times, rng, samples=10)
    configs = [
        ("chain_uniform_sector", "chain", "uniform_mixed_field", ["reflection"]),
        ("chain_symmetry_broken", "chain", "symmetry_broken_mixed_field", []),
        ("ring_uniform_sector", "ring", "uniform_mixed_field", ["reflection"]),
        ("ring_symmetry_broken", "ring", "symmetry_broken_mixed_field", []),
        ("ladder_uniform_sector", "ladder", "uniform_mixed_field", ["reflection"]),
        ("ladder_symmetry_broken", "ladder", "symmetry_broken_mixed_field", []),
        ("chain_xx_integrable_control", "chain", "xx_integrable", []),
    ]
    rows = [
        evaluate_row(label, topology, kind, n_qubits, beta, syms, sff_times, goe_ref, poisson_ref, rng)
        for label, topology, kind, syms in configs
    ]
    svg_path = Path(__file__).with_suffix(".svg")
    write_svg(svg_path, rows)

    extracted = [row for row in rows if row.bound_ratio is not None]
    by_topology = {row.label: row.bound_ratio for row in extracted}
    rejected = [row.label for row in rows if row.status == "not_extractable"]
    if not extracted:
        status = "certified_regularized_otoc_no_extractable_rows"
    elif len(extracted) < 3:
        status = "certified_regularized_otoc_sparse_extractable_rows"
    else:
        status = "certified_regularized_otoc_rerun_completed"

    output = {
        "task": "Phase 8 certified regularized OTOC rerun",
        "scope": {
            "status": "gated_regularized_otoc_not_signature",
            "precommitment": [
                "report lambda_L only for certified Hamiltonians",
                "sector-projected OTOC uses symmetry-adapted operators",
                "null hypothesis is no stable topology-dependent c-pattern",
            ],
            "svg_plot": str(svg_path),
        },
        "parameters": {
            "n_qubits": n_qubits,
            "beta": beta,
            "fit_rule": "regularized C(t)-C(0), R^2 >= 0.95, before 0.30 saturation",
        },
        "results": [result_dict(row) for row in rows],
        "summary": {
            "extractable_bound_ratios": by_topology,
            "rejected_not_extractable": rejected,
            "interpretation": (
                "Rows rejected by the chaos certificate are explicit.  Extracted "
                "ratios are post-certification diagnostics, not physical signatures."
            ),
        },
        "verdict": {
            "status": status,
            "meaning": (
                "The certified rerun is now gated.  Whether topology-dependence "
                "survives depends only on rows with certified Hamiltonians and "
                "valid fit windows."
            ),
        },
    }
    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()
