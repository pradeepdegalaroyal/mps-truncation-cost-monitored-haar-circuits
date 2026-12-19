"""Figures for the study (written as 200 dpi PNG files).

Palette: one accent colour (blue) with greys. Every figure has a title, labelled axes and a
legend where several series are shown.
"""

from __future__ import annotations

import csv
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from numpy.typing import NDArray  # noqa: E402

ACCENT = "#1f4e9a"
GREYS = ("#111111", "#3d3d3d", "#666666", "#8c8c8c", "#b5b5b5", "#d6d6d6")
_LINESTYLES = ("-", "--", "-.", ":", (0, (5, 1)), (0, (1, 1)))
_MARKERS = ("o", "s", "^", "D", "v", "P")
DPI = 200


def _read_rows(path: Path) -> list[dict[str, Any]]:
    """Read a CSV file into a list of dictionaries with numeric conversion."""
    with path.open(encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    for row in rows:
        for key, value in row.items():
            try:
                row[key] = float(value)
            except (TypeError, ValueError):
                pass
    return rows


def _select(rows: list[dict[str, Any]], **conditions: Any) -> list[dict[str, Any]]:
    """Return rows whose fields equal the given values (numeric fields compared as floats)."""
    out = []
    for row in rows:
        ok = True
        for key, value in conditions.items():
            if isinstance(value, (int, float)) and not isinstance(value, bool):
                ok = ok and float(row[key]) == float(value)
            else:
                ok = ok and row[key] == value
        if ok:
            out.append(row)
    return out


def _series(rows: list[dict[str, Any]]) -> tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.float64]]:
    """Return sorted rate, mean and std arrays from long-format rows."""
    rows = sorted(rows, key=lambda r: float(r["p"]))
    return (
        np.array([float(r["p"]) for r in rows]),
        np.array([float(r["mean"]) for r in rows]),
        np.array([float(r["std"]) for r in rows]),
    )


def _shade(ax: Any, x: NDArray[np.float64], mean: NDArray[np.float64], std: NDArray[np.float64], color: str, label: str, style: Any, marker: str) -> None:
    """Draw a mean line with a shaded mean ± std band."""
    ax.fill_between(x, mean - std, mean + std, color=color, alpha=0.15, linewidth=0)
    ax.plot(x, mean, color=color, linestyle=style, marker=marker, markersize=3.5, linewidth=1.4, label=label)


def figure_entanglement(results: Path, out: Path) -> None:
    """Line-band plot of half-chain entanglement against measurement rate for exact sizes."""
    rows = _read_rows(results / "exact_entanglement.csv")
    sizes = sorted({int(r["n_sites"]) for r in rows})
    fig, ax = plt.subplots(figsize=(6.4, 4.4))
    for i, n in enumerate(sizes):
        x, mean, std = _series(_select(rows, n_sites=n))
        color = ACCENT if i == len(sizes) - 1 else GREYS[min(i, len(GREYS) - 1)]
        _shade(ax, x, mean, std, color, f"L = {n}", _LINESTYLES[i % len(_LINESTYLES)], _MARKERS[i % len(_MARKERS)])
    ax.set_title("Half-chain entanglement entropy of monitored Haar circuits (exact)")
    ax.set_xlabel("Measurement probability p per site and layer (dimensionless)")
    ax.set_ylabel("Half-chain entropy S (bits)")
    ax.legend(title="System size (qubits)", fontsize=8, title_fontsize=8, frameon=False)
    ax.grid(alpha=0.25, linewidth=0.5)
    fig.tight_layout()
    fig.savefig(out / "fig1_entanglement_vs_rate.png", dpi=DPI)
    plt.close(fig)


def figure_mps_cost_multiples(results: Path, out: Path, chi_caps: tuple[int, ...]) -> None:
    """Small multiples: central-bond truncation cost against rate, one panel per bond cap."""
    rows = _read_rows(results / "mps_truncation_cost.csv")
    fig, axes = plt.subplots(1, len(chi_caps), figsize=(6.4 * len(chi_caps) / 1.25, 4.2), sharey=True)
    axes = np.atleast_1d(axes)
    sizes = sorted({int(r["n_sites"]) for r in rows})
    for ax, chi in zip(axes, chi_caps):
        for i, n in enumerate(sizes):
            x, mean, std = _series(_select(_select(rows, n_sites=n, chi_cap=chi, metric="central_discard")))
            color = ACCENT if i == len(sizes) - 1 else GREYS[min(i, len(GREYS) - 1)]
            _shade(ax, x, np.log10(np.maximum(mean, 1e-12)), std / (np.maximum(mean, 1e-12) * np.log(10)), color, f"L = {n}", _LINESTYLES[i % len(_LINESTYLES)], _MARKERS[i % len(_MARKERS)])
        ax.set_title(f"Bond cap chi = {chi}")
        ax.set_xlabel("Measurement probability p (dimensionless)")
        ax.grid(alpha=0.25, linewidth=0.5)
    axes[0].set_ylabel("log10 central-bond discarded weight per gate")
    axes[-1].legend(title="System size (qubits)", fontsize=8, title_fontsize=8, frameon=False)
    fig.suptitle("MPS truncation cost of monitored Haar circuits (small multiples, shared axes)")
    fig.tight_layout()
    fig.savefig(out / "fig2_mps_cost_small_multiples.png", dpi=DPI)
    plt.close(fig)


def figure_cost_heatmap(results: Path, out: Path, chi: int) -> None:
    """Annotated heatmap of log10 central-bond discarded weight over size and rate."""
    rows = _read_rows(results / "mps_truncation_cost.csv")
    sizes = sorted({int(r["n_sites"]) for r in rows})
    rates = sorted({float(r["p"]) for r in rows})
    grid = np.zeros((len(sizes), len(rates)))
    for i, n in enumerate(sizes):
        for j, p in enumerate(rates):
            row = _select(rows, n_sites=n, chi_cap=chi, metric="central_discard", p=p)[0]
            grid[i, j] = np.log10(max(float(row["mean"]), 1e-12))
    fig, ax = plt.subplots(figsize=(8.2, 4.2))
    image = ax.imshow(grid, aspect="auto", cmap="Greys", origin="lower")
    ax.set_xticks(range(len(rates)))
    ax.set_xticklabels([f"{p:.2f}" for p in rates], rotation=90, fontsize=7)
    ax.set_yticks(range(len(sizes)))
    ax.set_yticklabels([str(n) for n in sizes])
    for i in range(len(sizes)):
        for j in range(len(rates)):
            colour = "white" if grid[i, j] > np.median(grid) else ACCENT
            ax.text(j, i, f"{grid[i, j]:.1f}", ha="center", va="center", fontsize=6, color=colour)
    cbar = fig.colorbar(image, ax=ax)
    cbar.set_label("log10 central-bond discarded weight (dimensionless)")
    ax.set_title(f"Truncation cost over system size and rate (bond cap chi = {chi}, mean over seeds)")
    ax.set_xlabel("Measurement probability p (dimensionless)")
    ax.set_ylabel("System size L (qubits)")
    fig.tight_layout()
    fig.savefig(out / f"fig3_cost_heatmap_chi{chi}.png", dpi=DPI)
    plt.close(fig)


def figure_stabilizer(results: Path, out: Path, crossings: list[dict[str, Any]]) -> None:
    """Clifford half-chain entanglement for large systems with crossing markers."""
    rows = _read_rows(results / "stabilizer_entanglement.csv")
    sizes = sorted({int(r["n_sites"]) for r in rows})
    fig, ax = plt.subplots(figsize=(6.4, 4.4))
    for i, n in enumerate(sizes):
        x, mean, std = _series(_select(rows, n_sites=n))
        color = ACCENT if i == len(sizes) - 1 else GREYS[min(i, len(GREYS) - 1)]
        _shade(ax, x, mean, std, color, f"L = {n}", _LINESTYLES[i % len(_LINESTYLES)], _MARKERS[i % len(_MARKERS)])
    for c in crossings:
        if np.isfinite(c["p_cross"]):
            ax.axvline(c["p_cross"], color="#888888", linestyle=":", linewidth=1)
    ax.set_title("Clifford (stabiliser) monitored circuits: half-chain entropy at large sizes")
    ax.set_xlabel("Measurement probability p per site and layer (dimensionless)")
    ax.set_ylabel("Half-chain entropy S (bits)")
    ax.legend(title="System size (qubits)", fontsize=8, title_fontsize=8, frameon=False)
    ax.grid(alpha=0.25, linewidth=0.5)
    fig.tight_layout()
    fig.savefig(out / "fig4_clifford_entanglement_large_L.png", dpi=DPI)
    plt.close(fig)


def figure_crossings(crossings: dict[str, Any], out: Path) -> None:
    """Crossing estimates with 95% bootstrap intervals for each observable and size pair."""
    groups = [
        ("Exact entanglement (Haar)", crossings["entanglement_exact_haar"], "p_cross"),
        ("MPS cost, chi = 16 (Haar)", [c for c in crossings["mps_cost_haar"] if c["chi_cap"] == 16], "p_cross"),
        ("MPS cost, chi = 32 (Haar)", [c for c in crossings["mps_cost_haar"] if c["chi_cap"] == 32], "p_cross"),
        ("Stabiliser entanglement (Clifford)", crossings["entanglement_stabilizer_clifford"], "p_cross"),
    ]
    fig, ax = plt.subplots(figsize=(7.4, 4.6))
    y = 0
    ticks, labels = [], []
    for name, entries, key in groups:
        for entry in entries:
            if not np.isfinite(entry[key]):
                continue
            low = entry["ci95_low"] if np.isfinite(entry["ci95_low"]) else entry[key]
            high = entry["ci95_high"] if np.isfinite(entry["ci95_high"]) else entry[key]
            colour = ACCENT if name.startswith("MPS cost, chi = 32") else "#444444"
            ax.errorbar(entry[key], y, xerr=[[entry[key] - low], [high - entry[key]]], fmt="o", color=colour, capsize=3, markersize=4)
            ticks.append(y)
            labels.append(f"{name}: L {int(entry.get('L_small', 0))} vs {int(entry.get('L_large', 0))}")
            y += 1
        y += 0.5
    ax.set_yticks(ticks)
    ax.set_yticklabels(labels, fontsize=7)
    ax.invert_yaxis()
    ax.set_xlabel("Estimated crossing measurement probability p_cross (dimensionless)")
    ax.set_title("Size-crossing estimates of the transition location, 95% bootstrap intervals over seeds")
    ax.grid(alpha=0.25, linewidth=0.5, axis="x")
    fig.tight_layout()
    fig.savefig(out / "fig5_crossing_estimates.png", dpi=DPI)
    plt.close(fig)
