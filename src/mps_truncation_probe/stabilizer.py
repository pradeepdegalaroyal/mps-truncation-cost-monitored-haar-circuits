"""Stabiliser-tableau simulator (Aaronson-Gottesman representation) for Clifford circuits.

This is the standard quantum-circuit baseline of the measurement-induced transition literature.
Clifford dynamics with Pauli Z measurements are classically simulable in polynomial time, so it
gives the half-chain entanglement at sizes (L up to 128) far beyond the statevector and MPS
baselines. Entanglement entropy of a stabiliser state on block A is
S_A = rank_GF2(generators restricted to A) - |A| (in bits).
"""

from __future__ import annotations

import numpy as np
from numpy.typing import NDArray

from .gates import CircuitRandomness


def _pauli_phase(x1: NDArray[np.int64], z1: NDArray[np.int64], x2: NDArray[np.int64], z2: NDArray[np.int64]) -> NDArray[np.int64]:
    """Return the exponent g of i in the product of two single-qubit Paulis (Aaronson-Gottesman)."""
    y_case = z2 - x2
    x_case = x2 * (2 * z2 - 1)
    z_case = z2 * (1 - 2 * x2)
    return np.where(
        (x1 == 1) & (z1 == 1),
        y_case,
        np.where((x1 == 1) & (z1 == 0), x_case, np.where((x1 == 0) & (z1 == 1), z_case, 0)),
    )


def gf2_rank(matrix: NDArray[np.bool_]) -> int:
    """Return the rank of a boolean matrix over GF(2) by Gaussian elimination."""
    work = matrix.copy()
    n_rows, n_cols = work.shape
    rank = 0
    for col in range(n_cols):
        if rank == n_rows:
            break
        candidates = np.flatnonzero(work[rank:, col])
        if candidates.size == 0:
            continue
        pivot = rank + int(candidates[0])
        if pivot != rank:
            work[[rank, pivot]] = work[[pivot, rank]]
        mask = work[:, col].copy()
        mask[rank] = False
        work[mask] ^= work[rank]
        rank += 1
    return rank


class StabilizerState:
    """Stabiliser tableau of ``n`` qubits, initialised to |0...0>.

    Rows 0..n-1 hold destabilisers and rows n..2n-1 hold stabilisers. Phases are stored as bits.

    Args:
        n_qubits: Number of qubits.
    """

    def __init__(self, n_qubits: int) -> None:
        self.n = n_qubits
        self.x = np.zeros((2 * n_qubits, n_qubits), dtype=bool)
        self.z = np.zeros((2 * n_qubits, n_qubits), dtype=bool)
        self.r = np.zeros(2 * n_qubits, dtype=bool)
        idx = np.arange(n_qubits)
        self.x[idx, idx] = True
        self.z[n_qubits + idx, idx] = True

    def apply(self, name: str, q0: int, q1: int = -1) -> None:
        """Apply a Clifford primitive: ``"H"``, ``"S"`` or ``"CX"`` (control q0, target q1)."""
        if name == "H":
            xq = self.x[:, q0].copy()
            zq = self.z[:, q0].copy()
            self.r ^= xq & zq
            self.x[:, q0] = zq
            self.z[:, q0] = xq
        elif name == "S":
            self.r ^= self.x[:, q0] & self.z[:, q0]
            self.z[:, q0] ^= self.x[:, q0]
        elif name == "CX":
            self.r ^= self.x[:, q0] & self.z[:, q1] & ~(self.x[:, q1] ^ self.z[:, q0])
            self.x[:, q1] ^= self.x[:, q0]
            self.z[:, q0] ^= self.z[:, q1]
        else:
            raise ValueError(f"unknown primitive {name!r}")

    def _rowsum(self, rows: NDArray[np.int64], pivot: int) -> None:
        """Multiply the given rows by row ``pivot`` in place (Aaronson-Gottesman rowsum)."""
        xp = self.x[pivot].astype(np.int64)
        zp = self.z[pivot].astype(np.int64)
        xr = self.x[rows].astype(np.int64)
        zr = self.z[rows].astype(np.int64)
        g_total = _pauli_phase(xp[None, :], zp[None, :], xr, zr).sum(axis=1)
        total = (2 * self.r[rows].astype(np.int64) + 2 * int(self.r[pivot]) + g_total) % 4
        self.r[rows] = total // 2 == 1
        self.x[rows] ^= self.x[pivot]
        self.z[rows] ^= self.z[pivot]

    def measure_z(self, qubit: int, u: float) -> int:
        """Measure ``qubit`` in the Z basis; a random outcome uses ``u`` (0 if u < 1/2).

        Args:
            qubit: Qubit index.
            u: Uniform variate in [0, 1).

        Returns:
            The measurement outcome (0 or 1).
        """
        n = self.n
        anticommuting = np.flatnonzero(self.x[n:, qubit])
        if anticommuting.size:
            pivot = n + int(anticommuting[0])
            rows = np.flatnonzero(self.x[:, qubit])
            rows = rows[rows != pivot]
            if rows.size:
                self._rowsum(rows, pivot)
            destab = pivot - n
            self.x[destab] = self.x[pivot]
            self.z[destab] = self.z[pivot]
            self.r[destab] = self.r[pivot]
            self.x[pivot] = False
            self.z[pivot] = False
            self.z[pivot, qubit] = True
            outcome = 1 if u >= 0.5 else 0
            self.r[pivot] = bool(outcome)
            return outcome
        phase = 0
        xs = np.zeros(n, dtype=np.int64)
        zs = np.zeros(n, dtype=np.int64)
        for i in np.flatnonzero(self.x[:n, qubit]):
            row = n + int(i)
            g_sum = int(_pauli_phase(self.x[row].astype(np.int64), self.z[row].astype(np.int64), xs, zs).sum())
            phase = (phase + 2 * int(self.r[row]) + g_sum) % 4
            xs ^= self.x[row].astype(np.int64)
            zs ^= self.z[row].astype(np.int64)
        return phase // 2

    def entropy_bits(self, cut: int) -> float:
        """Entanglement entropy in bits of sites 0..cut-1 (a stabiliser state)."""
        n = self.n
        block = np.hstack([self.x[n:, :cut], self.z[n:, :cut]])
        return float(gf2_rank(block) - cut)


def simulate_stabilizer(rand: CircuitRandomness, p: float) -> float:
    """Run one Clifford monitored trajectory and return the half-chain entropy in bits.

    Args:
        rand: Shared randomness; must use the ``clifford`` ensemble.
        p: Per-site, per-layer measurement probability.

    Returns:
        Half-chain entanglement entropy in bits at the final time.

    Raises:
        ValueError: If the randomness was not sampled from the Clifford ensemble.
    """
    if rand.ensemble != "clifford":
        raise ValueError("the stabiliser simulator needs the clifford ensemble")
    n = rand.n_sites
    state = StabilizerState(n)
    for layer in range(rand.n_layers):
        for gate in rand.gates[layer]:
            for name, q0, q1 in gate.primitives:
                state.apply(name, q0, q1)
        for site in range(n - 1, -1, -1):
            if rand.meas_u[layer, site] < p:
                state.measure_z(site, float(rand.outcome_u[layer, site]))
    return state.entropy_bits(n // 2)
