"""Resumable parameter sweeps, aggregation and crossing analysis.

Work is split into chunks, one per (simulator, gate ensemble, number of sites, bond cap). A
chunk stores one JSON file in ``results/chunks``; each measurement rate is written as soon as
it finishes, so an interrupted run resumes at the first missing rate and never recomputes
finished data.
"""

from __future__ import annotations

import csv
import json
import os
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
from numpy.typing import NDArray

from .analysis import bootstrap_crossing, summarise_over_seeds
from .exact import simulate_exact
from .gates import CircuitRandomness, sample_randomness
from .mps import simulate_mps
from .stabilizer import simulate_stabilizer


@dataclass(frozen=True)
class SweepConfig:
    """Parameters of one complete experiment run.

    Attributes:
        p_grid: Measurement probabilities per site and layer.
        seeds: Experiment seeds (each seed is one independent replicate).
        trajectories_per_seed: Independent circuit trajectories per seed.
        time_factor: Number of brickwork layers per site, T = time_factor * L.
        exact_sizes: System sizes of the exact statevector simulator.
        mps_sizes: System sizes of the MPS simulator (Haar ensemble).
        chi_caps: Bond-dimension caps of the MPS simulator.
        stabilizer_sizes: System sizes of the Clifford stabiliser simulator.
        ablation_sizes: System sizes of the Clifford ensemble run through the MPS simulator.
        n_bootstrap: Number of bootstrap resamples over seeds for crossing intervals.
    """

    p_grid: tuple[float, ...]
    seeds: tuple[int, ...]
    trajectories_per_seed: int
    time_factor: int
    exact_sizes: tuple[int, ...]
    mps_sizes: tuple[int, ...]
    chi_caps: tuple[int, ...]
    stabilizer_sizes: tuple[int, ...]
    ablation_sizes: tuple[int, ...]
    n_bootstrap: int


FULL_CONFIG = SweepConfig(
    p_grid=tuple(float(round(v, 3)) for v in np.arange(0.0, 0.5001, 0.025)),
    seeds=(0, 1, 2, 3, 4),
    trajectories_per_seed=3,
    time_factor=4,
    exact_sizes=(6, 8, 10, 12, 14, 16),
    mps_sizes=(8, 12, 16, 20, 24, 32),
    chi_caps=(16, 32),
    stabilizer_sizes=(16, 32, 64, 128),
    ablation_sizes=(8, 12, 16, 20),
    n_bootstrap=2000,
)

QUICK_CONFIG = SweepConfig(
    p_grid=(0.0, 0.15, 0.3),
    seeds=(0, 1),
    trajectories_per_seed=1,
    time_factor=2,
    exact_sizes=(6, 8),
    mps_sizes=(8, 12),
    chi_caps=(8,),
    stabilizer_sizes=(16, 32),
    ablation_sizes=(8,),
    n_bootstrap=50,
)


@dataclass(frozen=True)
class ChunkTask:
    """One resumable unit of work."""

    simulator: str  # "exact", "mps" or "stabilizer"
    ensemble: str  # "haar" or "clifford"
    n_sites: int
    chi_cap: int  # 0 when not applicable

    @property
    def stem(self) -> str:
        """File stem of the chunk result."""
        return f"{self.simulator}_{self.ensemble}_L{self.n_sites}_chi{self.chi_cap}"


def _record(task: ChunkTask, rand: CircuitRandomness, p: float) -> dict[str, float | int]:
    """Run one simulator on one trajectory and return its scalar outputs."""
    if task.simulator == "exact":
        return {"entropy": simulate_exact(rand, p).entropy}
    if task.simulator == "mps":
        run = simulate_mps(rand, p, task.chi_cap)
        return {
            "entropy": run.entropy,
            "central_discard": run.central_discard,
            "total_discard": run.total_discard,
            "max_bond": run.max_bond,
        }
    if task.simulator == "stabilizer":
        return {"entropy": simulate_stabilizer(rand, p)}
    raise ValueError(f"unknown simulator {task.simulator!r}")


def run_chunk(task: ChunkTask, cfg: SweepConfig, out_dir: Path) -> Path:
    """Compute (or resume) one chunk and store every finished measurement rate.

    Args:
        task: The chunk to compute.
        cfg: Sweep configuration.
        out_dir: Directory for chunk files.

    Returns:
        Path of the chunk JSON file.
    """
    out_dir.mkdir(parents=True, exist_ok=True)
    path = out_dir / f"{task.stem}.json"
    data: dict[str, Any] = json.loads(path.read_text(encoding="utf-8")) if path.exists() else {}
    n_layers = cfg.time_factor * task.n_sites
    randomness = {
        (seed, traj): sample_randomness(task.n_sites, n_layers, task.ensemble, seed, traj)
        for seed in cfg.seeds
        for traj in range(cfg.trajectories_per_seed)
    }
    for p in cfg.p_grid:
        key = f"{p:.3f}"
        if key in data:
            continue
        records = []
        for seed in cfg.seeds:
            for traj in range(cfg.trajectories_per_seed):
                row: dict[str, Any] = {"seed": seed, "traj": traj}
                row.update(_record(task, randomness[(seed, traj)], p))
                records.append(row)
        data[key] = records
        _atomic_write(path, data)
    return path


def _atomic_write(path: Path, payload: dict[str, Any]) -> None:
    """Write JSON to a temporary file and move it into place."""
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(payload, indent=1), encoding="utf-8")
    os.replace(tmp, path)


def build_tasks(cfg: SweepConfig) -> list[ChunkTask]:
    """List every chunk of the full study."""
    tasks = [ChunkTask("exact", "haar", n, 0) for n in cfg.exact_sizes]
    tasks += [ChunkTask("mps", "haar", n, chi) for n in cfg.mps_sizes for chi in cfg.chi_caps]
    tasks += [ChunkTask("stabilizer", "clifford", n, 0) for n in cfg.stabilizer_sizes]
    tasks += [ChunkTask("mps", "clifford", n, chi) for n in cfg.ablation_sizes for chi in cfg.chi_caps]
    return tasks


def load_chunk(path: Path) -> dict[str, list[dict[str, Any]]]:
    """Load one chunk file."""
    return json.loads(path.read_text(encoding="utf-8"))


def _per_seed_means(records: list[dict[str, Any]], field: str) -> dict[int, float]:
    """Average a field over the trajectories of each seed."""
    grouped: dict[int, list[float]] = {}
    for row in records:
        grouped.setdefault(int(row["seed"]), []).append(float(row[field]))
    return {seed: float(np.mean(vals)) for seed, vals in grouped.items()}


def seed_matrix(chunk: dict[str, list[dict[str, Any]]], p_grid: tuple[float, ...], field: str, seeds: tuple[int, ...]) -> NDArray[np.float64]:
    """Return per-seed means as a matrix of shape (seeds, rates)."""
    matrix = np.zeros((len(seeds), len(p_grid)))
    for j, p in enumerate(p_grid):
        means = _per_seed_means(chunk[f"{p:.3f}"], field)
        for i, seed in enumerate(seeds):
            matrix[i, j] = means[seed]
    return matrix


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    """Write a list of dictionaries as CSV."""
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        return
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


def aggregate_table(
    chunk_dir: Path, cfg: SweepConfig, simulator: str, ensemble: str, sizes: tuple[int, ...], chi_caps: tuple[int, ...], field: str
) -> list[dict[str, Any]]:
    """Return mean and standard deviation over seeds for every (size, cap, rate)."""
    rows: list[dict[str, Any]] = []
    for n in sizes:
        for chi in chi_caps:
            task = ChunkTask(simulator, ensemble, n, chi)
            chunk = load_chunk(chunk_dir / f"{task.stem}.json")
            matrix = seed_matrix(chunk, cfg.p_grid, field, cfg.seeds)
            for j, p in enumerate(cfg.p_grid):
                summary = summarise_over_seeds(matrix[:, j])
                rows.append(
                    {
                        "simulator": simulator,
                        "ensemble": ensemble,
                        "n_sites": n,
                        "chi_cap": chi,
                        "p": p,
                        "metric": field,
                        "mean": summary.mean,
                        "std": summary.std,
                        "n_seeds": len(cfg.seeds),
                        "n_trajectories": len(cfg.seeds) * cfg.trajectories_per_seed,
                    }
                )
    return rows


def _log_probe(values: NDArray[np.float64]) -> NDArray[np.float64]:
    """Return log10 of a non-negative probe with a floor to keep the logarithm finite."""
    return np.log10(np.maximum(values, 1e-300))


def crossing_report(chunk_dir: Path, cfg: SweepConfig, rng: np.random.Generator) -> dict[str, Any]:
    """Estimate size crossings for every observable and pair of sizes."""
    p_grid = np.array(cfg.p_grid)
    report: dict[str, Any] = {"entanglement_exact_haar": [], "mps_cost_haar": [], "entanglement_stabilizer_clifford": [], "mps_cost_clifford_ablation": []}

    def pairs(sizes: tuple[int, ...]) -> list[tuple[int, int]]:
        return list(zip(sizes[:-1], sizes[1:]))

    def load_matrix(sim: str, ens: str, n: int, chi: int, field: str) -> NDArray[np.float64]:
        chunk = load_chunk(chunk_dir / f"{ChunkTask(sim, ens, n, chi).stem}.json")
        return seed_matrix(chunk, cfg.p_grid, field, cfg.seeds)

    for a, b in pairs(cfg.exact_sizes):
        ma = load_matrix("exact", "haar", a, 0, "entropy")
        mb = load_matrix("exact", "haar", b, 0, "entropy")
        point, low, high = bootstrap_crossing(p_grid, ma, mb, cfg.n_bootstrap, rng)
        report["entanglement_exact_haar"].append({"L_small": a, "L_large": b, "p_cross": point, "ci95_low": low, "ci95_high": high})

    for chi in cfg.chi_caps:
        for a, b in pairs(cfg.mps_sizes):
            ma = _log_probe(load_matrix("mps", "haar", a, chi, "central_discard"))
            mb = _log_probe(load_matrix("mps", "haar", b, chi, "central_discard"))
            point, low, high = bootstrap_crossing(p_grid, ma, mb, cfg.n_bootstrap, rng)
            report["mps_cost_haar"].append({"chi_cap": chi, "L_small": a, "L_large": b, "p_cross": point, "ci95_low": low, "ci95_high": high})

    for a, b in pairs(cfg.stabilizer_sizes):
        ma = load_matrix("stabilizer", "clifford", a, 0, "entropy")
        mb = load_matrix("stabilizer", "clifford", b, 0, "entropy")
        point, low, high = bootstrap_crossing(p_grid, ma, mb, cfg.n_bootstrap, rng)
        report["entanglement_stabilizer_clifford"].append({"L_small": a, "L_large": b, "p_cross": point, "ci95_low": low, "ci95_high": high})

    for chi in cfg.chi_caps:
        for a, b in pairs(cfg.ablation_sizes):
            ma = _log_probe(load_matrix("mps", "clifford", a, chi, "central_discard"))
            mb = _log_probe(load_matrix("mps", "clifford", b, chi, "central_discard"))
            point, low, high = bootstrap_crossing(p_grid, ma, mb, cfg.n_bootstrap, rng)
            report["mps_cost_clifford_ablation"].append({"chi_cap": chi, "L_small": a, "L_large": b, "p_cross": point, "ci95_low": low, "ci95_high": high})
    return report


def run_validation(cfg: SweepConfig) -> dict[str, Any]:
    """Check the simulators against each other on shared randomness.

    Returns:
        Maximum absolute deviations of the entanglement entropies between simulators, and the
        discarded weight of a bond cap that is large enough to be exact.
    """
    exact_vs_mps = 0.0
    exact_vs_stab = 0.0
    discard_uncapped = 0.0
    discard_capped_small = 0.0
    trials = 0
    for seed in (0, 1, 2):
        for traj in range(2):
            for p in (0.0, 0.2, 0.5):
                rand = sample_randomness(8, 16, "haar", seed, traj)
                exact = simulate_exact(rand, p)
                mps = simulate_mps(rand, p, 256)
                exact_vs_mps = max(exact_vs_mps, max(abs(a - b) for a, b in zip(exact.cut_entropies, mps.cut_entropies)))
                discard_uncapped = max(discard_uncapped, mps.total_discard)
                capped = simulate_mps(rand, p, 16)
                discard_capped_small = max(discard_capped_small, capped.total_discard)
                clifford = sample_randomness(8, 16, "clifford", seed, traj)
                exact_c = simulate_exact(clifford, p)
                exact_vs_stab = max(exact_vs_stab, abs(simulate_stabilizer(clifford, p) - exact_c.entropy))
                trials += 1
    return {
        "trials": trials,
        "max_abs_entropy_diff_exact_vs_mps_uncapped_bits": exact_vs_mps,
        "max_abs_entropy_diff_exact_vs_stabilizer_bits": exact_vs_stab,
        "max_total_discard_uncapped_mps": discard_uncapped,
        "max_total_discard_mps_cap16_at_L8": discard_capped_small,
        "config_note": "L=8 with bond cap 16 is exact because the largest half-chain Schmidt rank is 16",
    }


def run_time_convergence(cfg: SweepConfig, out_dir: Path) -> list[dict[str, Any]]:
    """Compare the probes at several run lengths T = factor * L to check steady-state convergence."""
    rows: list[dict[str, Any]] = []
    n_exact, n_mps = 12, 16
    rates = (0.1, 0.25, 0.35)
    for factor in (2, 4, 6):
        for p in rates:
            exact_vals = []
            mps_vals = []
            for seed in cfg.seeds:
                for traj in range(cfg.trajectories_per_seed):
                    rand = sample_randomness(n_exact, factor * n_exact, "haar", seed, traj)
                    exact_vals.append(simulate_exact(rand, p).entropy)
                    rand_m = sample_randomness(n_mps, factor * n_mps, "haar", seed, traj)
                    mps_vals.append(simulate_mps(rand_m, p, 32).central_discard)
            e = summarise_over_seeds(np.array(exact_vals))
            m = summarise_over_seeds(np.array(mps_vals))
            rows.append(
                {
                    "time_factor": factor,
                    "p": p,
                    "entropy_L12_bits_mean": e.mean,
                    "entropy_L12_bits_std": e.std,
                    "central_discard_L16_chi32_mean": m.mean,
                    "central_discard_L16_chi32_std": m.std,
                    "n_trajectories": len(exact_vals),
                }
            )
    write_csv(out_dir / "time_convergence.csv", rows)
    return rows
