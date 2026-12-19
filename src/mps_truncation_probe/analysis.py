"""Aggregation over seeds and size-crossing estimators.

A size crossing is the measurement rate at which the observable of a larger system stops
exceeding that of a smaller one. For the entanglement entropy the difference S(L2) - S(L1)
is positive in the volume-law phase and non-positive in the area-law phase, so its first
downward zero crossing estimates the transition for finite sizes. The same construction is
applied to log10 of the MPS truncation-cost probe.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray


@dataclass(frozen=True)
class Summary:
    """Mean and sample standard deviation over seeds."""

    mean: float
    std: float


def summarise_over_seeds(per_seed: NDArray[np.float64]) -> Summary:
    """Return mean and sample standard deviation of per-seed values.

    Args:
        per_seed: One value per seed.

    Returns:
        The mean and the sample standard deviation (ddof=1; 0 for a single seed).
    """
    std = float(np.std(per_seed, ddof=1)) if per_seed.size > 1 else 0.0
    return Summary(mean=float(np.mean(per_seed)), std=std)


def first_downward_crossing(p_grid: NDArray[np.float64], difference: NDArray[np.float64]) -> float:
    """Return the first rate where ``difference`` falls from positive to non-positive.

    The crossing is located by linear interpolation between the bracketing grid points.

    Args:
        p_grid: Increasing measurement rates.
        difference: Observable difference evaluated on ``p_grid``.

    Returns:
        The interpolated crossing rate, or NaN if no such sign change exists.
    """
    for i in range(len(p_grid) - 1):
        d0, d1 = difference[i], difference[i + 1]
        if d0 > 0.0 and d1 <= 0.0:
            frac = d0 / (d0 - d1)
            return float(p_grid[i] + frac * (p_grid[i + 1] - p_grid[i]))
    return float("nan")


def bootstrap_crossing(
    p_grid: NDArray[np.float64],
    values_small: NDArray[np.float64],
    values_large: NDArray[np.float64],
    n_resamples: int,
    rng: np.random.Generator,
) -> tuple[float, float, float]:
    """Estimate a size crossing and its 95% bootstrap interval over seeds.

    Args:
        p_grid: Measurement rates, shape (P,).
        values_small: Observable of the smaller system, shape (S, P) with one row per seed.
        values_large: Observable of the larger system, shape (S, P) with one row per seed.
        n_resamples: Number of bootstrap resamples of the seeds.
        rng: Random number generator.

    Returns:
        Point estimate, lower and upper 2.5% and 97.5% bootstrap quantiles (NaN if undefined).
    """
    point = first_downward_crossing(p_grid, values_large.mean(axis=0) - values_small.mean(axis=0))
    n_seeds = values_small.shape[0]
    estimates: list[float] = []
    for _ in range(n_resamples):
        pick = rng.integers(0, n_seeds, size=n_seeds)
        diff = values_large[pick].mean(axis=0) - values_small[pick].mean(axis=0)
        value = first_downward_crossing(p_grid, diff)
        if not np.isnan(value):
            estimates.append(value)
    if len(estimates) < max(10, n_resamples // 10):
        return point, float("nan"), float("nan")
    low, high = np.quantile(estimates, [0.025, 0.975])
    return point, float(low), float(high)
