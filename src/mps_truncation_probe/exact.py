"""Exact statevector reference simulator for monitored brickwork circuits.

The state is stored as a rank-L tensor of shape (2,)*L. This is the brute-force classical
baseline: its cost is 2**L amplitudes, so it is used only for L up to 16.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray

from .gates import CircuitRandomness


@dataclass(frozen=True)
class ExactRun:
    """Result of one exact trajectory.

    Attributes:
        entropy: Von Neumann entropy in bits of the half chain (sites 0..L//2-1).
        cut_entropies: Entropy in bits for every cut k = 1..L-1 (sites 0..k-1 versus the rest).
        final_state: Final normalised statevector as a flat array.
    """

    entropy: float
    cut_entropies: tuple[float, ...]
    final_state: NDArray[np.complex128]


def apply_two_qubit(psi: NDArray[np.complex128], unitary: NDArray[np.complex128], site: int) -> NDArray[np.complex128]:
    """Apply a 4x4 unitary to qubits ``site`` and ``site + 1`` of a rank-L state tensor.

    Args:
        psi: State tensor of shape (2,)*L.
        unitary: 4x4 matrix in the ordering |site, site+1>.
        site: Left qubit index.

    Returns:
        The updated state tensor.
    """
    gate = unitary.reshape(2, 2, 2, 2)
    out = np.tensordot(gate, psi, axes=([2, 3], [site, site + 1]))
    return np.moveaxis(out, [0, 1], [site, site + 1])


def measure_z(psi: NDArray[np.complex128], site: int, u: float) -> NDArray[np.complex128]:
    """Projectively measure qubit ``site`` in the Z basis with a Born-rule outcome.

    The outcome is 0 when ``u`` is below the outcome-0 probability and 1 otherwise.

    Args:
        psi: Normalised state tensor.
        site: Qubit index.
        u: Uniform variate in [0, 1) selecting the outcome.

    Returns:
        The renormalised post-measurement state tensor.
    """
    amp0 = np.take(psi, 0, axis=site)
    amp1 = np.take(psi, 1, axis=site)
    p0 = float(np.vdot(amp0, amp0).real)
    p1 = float(np.vdot(amp1, amp1).real)
    total = p0 + p1
    outcome = 0 if u < p0 / total else 1
    prob = p0 if outcome == 0 else p1
    new = np.zeros_like(psi)
    index: list[object] = [slice(None)] * psi.ndim
    index[site] = outcome
    new[tuple(index)] = np.take(psi, outcome, axis=site) / np.sqrt(prob)
    return new


def bipartite_entropy_bits(psi: NDArray[np.complex128], cut: int, n_sites: int) -> float:
    """Von Neumann entropy in bits of sites 0..cut-1 of a normalised state.

    Args:
        psi: State tensor or flat vector.
        cut: Number of sites in the left block (1..n_sites-1).
        n_sites: Total number of sites.

    Returns:
        The entanglement entropy in bits.
    """
    matrix = psi.reshape(2**cut, 2 ** (n_sites - cut))
    singular = np.linalg.svd(matrix, compute_uv=False)
    weights = singular**2
    weights = weights / weights.sum()
    weights = weights[weights > 1e-15]
    return float(-np.sum(weights * np.log2(weights)))


def simulate_exact(rand: CircuitRandomness, p: float) -> ExactRun:
    """Run one monitored trajectory with the exact statevector.

    Args:
        rand: Shared circuit and measurement randomness.
        p: Per-site, per-layer measurement probability.

    Returns:
        The entanglement entropies and the final state.
    """
    n = rand.n_sites
    psi = np.zeros((2,) * n, dtype=np.complex128)
    psi[(0,) * n] = 1.0
    for layer in range(rand.n_layers):
        for gate in rand.gates[layer]:
            psi = apply_two_qubit(psi, gate.unitary, gate.site)
        for site in range(n - 1, -1, -1):
            if rand.meas_u[layer, site] < p:
                psi = measure_z(psi, site, float(rand.outcome_u[layer, site]))
    cuts = tuple(bipartite_entropy_bits(psi, k, n) for k in range(1, n))
    return ExactRun(
        entropy=bipartite_entropy_bits(psi, n // 2, n),
        cut_entropies=cuts,
        final_state=psi.reshape(-1).copy(),
    )
