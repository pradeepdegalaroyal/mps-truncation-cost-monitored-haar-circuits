"""Reproduce every result and figure of the study with one command.

Usage:
    python experiments/run_all.py            # full study (about 1.5 to 2 hours on 4 worker processes)
    python experiments/run_all.py --quick    # smoke run (under one minute), writes results/quick only

Each chunk is saved as soon as it finishes (results/chunks/*.json). Re-running the command
skips every finished measurement rate, so an interrupted run resumes where it stopped.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

# Keep each worker to one BLAS thread: the study runs several worker processes on a laptop.
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "src"))

import numpy as np  # noqa: E402

from mps_truncation_probe import sweeps  # noqa: E402
from mps_truncation_probe.analysis import summarise_over_seeds  # noqa: E402


def _worker(args: tuple[sweeps.ChunkTask, sweeps.SweepConfig, str]) -> str:
    task, cfg, out_dir = args
    return str(sweeps.run_chunk(task, cfg, Path(out_dir)))


def main() -> None:
    """Run the full pipeline (or the quick smoke configuration)."""
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--quick", action="store_true", help="run the smoke configuration (under one minute)")
    parser.add_argument("--workers", type=int, default=4, help="worker processes (default 4)")
    args = parser.parse_args()

    cfg = sweeps.QUICK_CONFIG if args.quick else sweeps.FULL_CONFIG
    results = REPO / "results" / "quick" if args.quick else REPO / "results"
    chunk_dir = results / "chunks"
    results.mkdir(parents=True, exist_ok=True)
    started = time.time()

    print("[1/6] validating simulators on shared randomness")
    validation = sweeps.run_validation(cfg)
    (results / "validation.json").write_text(json.dumps(validation, indent=2), encoding="utf-8")

    print(f"[2/6] running {len(sweeps.build_tasks(cfg))} resumable chunks with {args.workers} workers")
    tasks = sweeps.build_tasks(cfg)
    jobs = [(task, cfg, str(chunk_dir)) for task in tasks]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for done in pool.map(_worker, jobs):
            print(f"      finished {Path(done).name}")

    print("[3/6] aggregating over seeds")
    sweeps.write_csv(results / "exact_entanglement.csv", sweeps.aggregate_table(chunk_dir, cfg, "exact", "haar", cfg.exact_sizes, (0,), "entropy"))
    mps_rows = sweeps.aggregate_table(chunk_dir, cfg, "mps", "haar", cfg.mps_sizes, cfg.chi_caps, "central_discard")
    mps_rows += sweeps.aggregate_table(chunk_dir, cfg, "mps", "haar", cfg.mps_sizes, cfg.chi_caps, "entropy")
    mps_rows += sweeps.aggregate_table(chunk_dir, cfg, "mps", "haar", cfg.mps_sizes, cfg.chi_caps, "max_bond")
    sweeps.write_csv(results / "mps_truncation_cost.csv", mps_rows)
    sweeps.write_csv(results / "stabilizer_entanglement.csv", sweeps.aggregate_table(chunk_dir, cfg, "stabilizer", "clifford", cfg.stabilizer_sizes, (0,), "entropy"))
    sweeps.write_csv(results / "ablation_clifford_mps.csv", sweeps.aggregate_table(chunk_dir, cfg, "mps", "clifford", cfg.ablation_sizes, cfg.chi_caps, "central_discard"))

    print("[4/6] estimating size crossings with seed bootstrap")
    rng = np.random.default_rng(20261219)
    crossings = sweeps.crossing_report(chunk_dir, cfg, rng)
    (results / "crossings.json").write_text(json.dumps(crossings, indent=2), encoding="utf-8")

    print("[5/6] time-convergence check")
    sweeps.run_time_convergence(cfg, results)

    print("[6/6] writing summary and figures")
    summary = _summary(results, cfg, crossings, validation)
    (results / "summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    if not args.quick:
        from mps_truncation_probe import figures

        figs = REPO / "figures"
        figs.mkdir(exist_ok=True)
        figures.figure_entanglement(results, figs)
        figures.figure_mps_cost_multiples(results, figs, cfg.chi_caps)
        figures.figure_cost_heatmap(results, figs, cfg.chi_caps[-1])
        figures.figure_stabilizer(results, figs, crossings["entanglement_stabilizer_clifford"])
        figures.figure_crossings(crossings, figs)
    print(f"done in {time.time() - started:.0f} s; outputs in {results}")


def _summary(results: Path, cfg: sweeps.SweepConfig, crossings: dict, validation: dict) -> dict:
    """Collect the headline numbers used in the README from the result files."""
    def pick(entries: list[dict], small: int, large: int) -> dict:
        """Return the pre-registered pair (12, 16) if present, otherwise the last available pair."""
        for entry in entries:
            if entry["L_small"] == small and entry["L_large"] == large:
                return entry
        return entries[-1]

    exact_pair = pick(crossings["entanglement_exact_haar"], 12, 16)
    mps_pair = pick([c for c in crossings["mps_cost_haar"] if c["chi_cap"] == cfg.chi_caps[-1]], 12, 16)
    stab_pair = crossings["entanglement_stabilizer_clifford"][-1]
    agree = bool(abs(mps_pair["p_cross"] - exact_pair["p_cross"]) <= 0.05)
    return {
        "preregistered_primary_comparison": "L=12 vs L=16 crossing of exact entropy and of MPS cost at chi=32; agreement tolerance 0.05 in p",
        "exact_entanglement_crossing_12_16": exact_pair,
        "mps_cost_crossing_12_16_chi32": mps_pair,
        "absolute_difference_in_p": abs(mps_pair["p_cross"] - exact_pair["p_cross"]),
        "agreement_within_tolerance": agree,
        "clifford_stabilizer_crossing_largest_pair": stab_pair,
        "validation": validation,
        "config": {
            "p_grid": list(cfg.p_grid),
            "seeds": list(cfg.seeds),
            "trajectories_per_seed": cfg.trajectories_per_seed,
            "time_factor": cfg.time_factor,
        },
    }


if __name__ == "__main__":
    main()
