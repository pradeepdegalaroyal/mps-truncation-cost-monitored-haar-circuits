"""Tests of the crossing estimator, the seed aggregation and the sweep bookkeeping."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from mps_truncation_probe.analysis import bootstrap_crossing, first_downward_crossing, summarise_over_seeds
from mps_truncation_probe.sweeps import QUICK_CONFIG, ChunkTask, run_chunk


def test_first_downward_crossing_interpolates() -> None:
    p = np.linspace(0.0, 1.0, 11)
    diff = 0.5 - p  # crosses zero at p = 0.5
    assert abs(first_downward_crossing(p, diff) - 0.5) < 1e-12


def test_no_crossing_returns_nan() -> None:
    p = np.linspace(0.0, 1.0, 5)
    assert np.isnan(first_downward_crossing(p, np.ones(5)))


def test_summary_is_mean_and_sample_std() -> None:
    summary = summarise_over_seeds(np.array([1.0, 2.0, 3.0]))
    assert summary.mean == 2.0
    assert abs(summary.std - 1.0) < 1e-12


def test_bootstrap_recovers_synthetic_crossing() -> None:
    rng = np.random.default_rng(0)
    p = np.linspace(0.0, 0.5, 21)
    small = rng.normal(0, 0.005, (5, 21))
    # large - small = 0.2 - p crosses zero at p = 0.2
    large = np.tile(0.2 - p, (5, 1)) + rng.normal(0, 0.005, (5, 21))
    point, low, high = bootstrap_crossing(p, small, large, n_resamples=200, rng=rng)
    assert abs(point - 0.2) < 0.02
    assert low <= point <= high
    # large - small = 1 + p stays positive: no crossing
    always_positive = np.tile(1.0 + p, (5, 1))
    assert np.isnan(bootstrap_crossing(p, small, always_positive, n_resamples=20, rng=rng)[0])


def test_chunk_is_resumable(tmp_path: Path) -> None:
    task = ChunkTask("exact", "haar", 6, 0)
    path = run_chunk(task, QUICK_CONFIG, tmp_path)
    first = json.loads(path.read_text(encoding="utf-8"))
    assert set(first) == {f"{p:.3f}" for p in QUICK_CONFIG.p_grid}
    run_chunk(task, QUICK_CONFIG, tmp_path)  # second call must not recompute or change data
    second = json.loads(path.read_text(encoding="utf-8"))
    assert first == second
