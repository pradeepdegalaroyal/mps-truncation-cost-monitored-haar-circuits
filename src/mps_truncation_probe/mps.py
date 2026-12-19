"""Matrix product state (MPS) simulator with bond-dimension truncation.

The state is kept in mixed-canonical form with an orthogonality centre: sites to the left of
the centre are left-isometric, sites to the right are right-isometric, and the centre tensor
carries the norm. In this form the Schmidt spectrum across a bond is the singular spectrum of
the local tensor, so each two-site update has an exact truncation error, and single-site Z
measurements have exact Born probabilities.

The probe reported by this module is the discarded weight (sum of the squared singular values
removed by truncation, relative to the total weight) of the gate on the central bond
(sites L//2-1 and L//2). It is a local, per-gate quantity whose growth with L at fixed bond
dimension cap is the classical cost signal studied in the project.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray

from .gates import CircuitRandomness

_SINGULAR_CUTOFF = 1e-14


class MixedCanonicalMPS:
    """Open-boundary MPS in mixed-canonical form with bond-dimension cap ``chi_cap``.

    Args:
        n_sites: Number of qubits.
        chi_cap: Maximum bond dimension kept after each two-site truncation.
    """

    def __init__(self, n_sites: int, chi_cap: int) -> None:
        if chi_cap < 1:
            raise ValueError("chi_cap must be positive")
        self.n_sites = n_sites
        self.chi_cap = chi_cap
        self.tensors: list[NDArray[np.complex128]] = []
        for _ in range(n_sites):
            tensor = np.zeros((1, 2, 1), dtype=np.complex128)
            tensor[0, 0, 0] = 1.0
            self.tensors.append(tensor)
        self.center = 0
        self.last_discard = 0.0

    def _shift_right(self, site: int) -> None:
        """Move the orthogonality centre from ``site`` to ``site + 1`` with a QR step."""
        left, _, right = self.tensors[site].shape
        q_mat, r_mat = np.linalg.qr(self.tensors[site].reshape(left * 2, right))
        self.tensors[site] = q_mat.reshape(left, 2, q_mat.shape[1])
        nxt = self.tensors[site + 1]
        self.tensors[site + 1] = (r_mat @ nxt.reshape(nxt.shape[0], -1)).reshape(r_mat.shape[0], 2, nxt.shape[2])

    def _shift_left(self, site: int) -> None:
        """Move the orthogonality centre from ``site`` to ``site - 1`` with a QR step."""
        left, _, right = self.tensors[site].shape
        q_mat, r_mat = np.linalg.qr(self.tensors[site].reshape(left, 2 * right).T)
        self.tensors[site] = q_mat.T.reshape(q_mat.shape[1], 2, right)
        prev = self.tensors[site - 1]
        self.tensors[site - 1] = (prev.reshape(-1, prev.shape[2]) @ r_mat.T).reshape(prev.shape[0], 2, r_mat.shape[0])

    def move_center(self, target: int) -> None:
        """Move the orthogonality centre to ``target``."""
        while self.center < target:
            self._shift_right(self.center)
            self.center += 1
        while self.center > target:
            self._shift_left(self.center)
            self.center -= 1

    def apply_gate(self, site: int, unitary: NDArray[np.complex128]) -> None:
        """Apply a two-qubit gate on ``site, site+1`` and truncate to ``chi_cap``.

        Sets ``self.last_discard`` to the relative discarded weight of this update.

        Args:
            site: Left site of the bond.
            unitary: 4x4 unitary in the ordering |site, site+1>.
        """
        self.move_center(site)
        left_tensor = self.tensors[site]
        right_tensor = self.tensors[site + 1]
        dl = left_tensor.shape[0]
        dr = right_tensor.shape[2]
        theta = left_tensor.reshape(dl * 2, -1) @ right_tensor.reshape(right_tensor.shape[0], 2 * dr)
        theta = np.matmul(unitary, theta.reshape(dl, 4, dr))
        u_mat, singular, vh_mat = np.linalg.svd(theta.reshape(dl * 2, 2 * dr), full_matrices=False)
        total = float(np.sum(singular**2))
        significant = int(np.count_nonzero(singular > _SINGULAR_CUTOFF * singular[0]))
        keep = max(1, min(self.chi_cap, significant))
        kept = singular[:keep]
        self.last_discard = float(np.sum(singular[keep:] ** 2) / total)
        kept = kept / np.sqrt(np.sum(kept**2))
        self.tensors[site] = u_mat[:, :keep].reshape(dl, 2, keep)
        self.tensors[site + 1] = (kept[:, None] * vh_mat[:keep]).reshape(keep, 2, dr)
        self.center = site + 1

    def measure_z(self, site: int, u: float) -> int:
        """Measure ``site`` in the Z basis with the Born rule and renormalise.

        Args:
            site: Qubit index.
            u: Uniform variate in [0, 1) selecting the outcome.

        Returns:
            The measurement outcome (0 or 1).
        """
        self.move_center(site)
        tensor = self.tensors[site]
        p0 = float(np.vdot(tensor[:, 0, :], tensor[:, 0, :]).real)
        p1 = float(np.vdot(tensor[:, 1, :], tensor[:, 1, :]).real)
        outcome = 0 if u < p0 / (p0 + p1) else 1
        prob = p0 if outcome == 0 else p1
        new = np.zeros_like(tensor)
        new[:, outcome, :] = tensor[:, outcome, :] / np.sqrt(prob)
        self.tensors[site] = new
        return outcome

    def half_chain_entropy(self, cut: int) -> float:
        """Entropy in bits of sites 0..cut-1 of the normalised state.

        Args:
            cut: Number of sites in the left block (1..n_sites-1).

        Returns:
            The entanglement entropy in bits.
        """
        self.move_center(cut - 1)
        tensor = self.tensors[cut - 1]
        left, _, right = tensor.shape
        singular = np.linalg.svd(tensor.reshape(left * 2, right), compute_uv=False)
        weights = singular**2
        weights = weights / weights.sum()
        weights = weights[weights > 1e-15]
        return float(-np.sum(weights * np.log2(weights)))

    def max_bond_dimension(self) -> int:
        """Return the largest bond dimension currently stored."""
        return max(t.shape[2] for t in self.tensors)

    def to_statevector(self) -> NDArray[np.complex128]:
        """Contract the MPS into a dense statevector (for validation on small systems)."""
        psi = self.tensors[0].reshape(-1, self.tensors[0].shape[2])
        for tensor in self.tensors[1:]:
            psi = psi @ tensor.reshape(tensor.shape[0], -1)
            psi = psi.reshape(-1, tensor.shape[2])
        return psi.reshape(-1)


@dataclass(frozen=True)
class MPSRun:
    """Result of one MPS trajectory.

    Attributes:
        entropy: Half-chain entropy in bits at the final time.
        central_discard: Mean relative discarded weight of the central-bond gate over the
            second half of the layers in which that gate acts (the truncation-cost probe).
        total_discard: Sum of relative discarded weights over all gates of the run.
        max_bond: Largest bond dimension at the final time.
        cut_entropies: Entropy in bits for every cut k = 1..L-1 at the final time.
    """

    entropy: float
    central_discard: float
    total_discard: float
    max_bond: int
    cut_entropies: tuple[float, ...]


def simulate_mps(rand: CircuitRandomness, p: float, chi_cap: int) -> MPSRun:
    """Run one monitored trajectory with a bond-dimension-capped MPS.

    Args:
        rand: Shared circuit and measurement randomness.
        p: Per-site, per-layer measurement probability.
        chi_cap: Bond dimension cap.

    Returns:
        The entropies, the truncation-cost probe and bookkeeping quantities.
    """
    n = rand.n_sites
    central = n // 2 - 1
    state = MixedCanonicalMPS(n, chi_cap)
    central_values: list[float] = []
    total = 0.0
    for layer in range(rand.n_layers):
        central_here: float | None = None
        for gate in rand.gates[layer]:
            state.apply_gate(gate.site, gate.unitary)
            total += state.last_discard
            if gate.site == central:
                central_here = state.last_discard
        if central_here is not None and layer >= rand.n_layers // 2:
            central_values.append(central_here)
        for site in range(n - 1, -1, -1):
            if rand.meas_u[layer, site] < p:
                state.measure_z(site, float(rand.outcome_u[layer, site]))
    cuts = tuple(state.half_chain_entropy(k) for k in range(1, n))
    central_mean = float(np.mean(central_values)) if central_values else 0.0
    return MPSRun(
        entropy=state.half_chain_entropy(n // 2),
        central_discard=central_mean,
        total_discard=total,
        max_bond=state.max_bond_dimension(),
        cut_entropies=cuts,
    )
