"""Gate ensembles and shared randomness for monitored brickwork qubit chains.

Two ensembles are provided.

* ``haar``: an independent Haar-random two-qubit unitary on every bond.
* ``clifford``: a CNOT dressed on each side by independently sampled single-qubit
  Clifford gates (drawn uniformly from the 24-element single-qubit Clifford group).
  This is the stabiliser ensemble used in the measurement-induced transition
  literature; it is not uniform over the two-qubit Clifford group.

All random numbers of a trajectory are derived from a seed that depends only on
(ensemble, seed, trajectory index, number of sites, number of layers). The measurement
decisions use fixed uniform variates compared with the measurement rate ``p`` at run
time, so every simulator replays the same circuit and the same measurement record for
every ``p`` (common random numbers).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray

ComplexMatrix = NDArray[np.complex128]

ENSEMBLES: tuple[str, ...] = ("haar", "clifford")
_ENSEMBLE_CODE: dict[str, int] = {"haar": 0, "clifford": 1}
_SEED_TAG = 20261219

_H = np.array([[1, 1], [1, -1]], dtype=np.complex128) / np.sqrt(2.0)
_S = np.array([[1, 0], [0, 1j]], dtype=np.complex128)
_CNOT = np.array(
    [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 0, 1], [0, 0, 1, 0]], dtype=np.complex128
)

Primitive = tuple[str, int, int]


def _canonical_key(matrix: ComplexMatrix) -> tuple[float, ...]:
    """Return a hashable key of a 2x2 unitary modulo global phase."""
    flat = matrix.ravel()
    pivot = int(np.argmax(np.abs(flat) > 1e-9))
    phase = flat[pivot] / abs(flat[pivot])
    normalised = matrix / phase
    parts = np.concatenate([normalised.real.ravel(), normalised.imag.ravel()])
    return tuple(float(v) for v in np.round(parts + 0.0, 6))


def _enumerate_single_qubit_cliffords() -> tuple[tuple[tuple[str, ...], ...], tuple[ComplexMatrix, ...]]:
    """Enumerate the 24 single-qubit Cliffords as words in H and S."""
    identity = np.eye(2, dtype=np.complex128)
    words: list[tuple[str, ...]] = [()]
    mats: list[ComplexMatrix] = [identity]
    seen = {_canonical_key(identity)}
    frontier = [0]
    while frontier:
        next_frontier: list[int] = []
        for idx in frontier:
            for name, gen in (("H", _H), ("S", _S)):
                candidate = gen @ mats[idx]
                key = _canonical_key(candidate)
                if key not in seen:
                    seen.add(key)
                    words.append(words[idx] + (name,))
                    mats.append(candidate)
                    next_frontier.append(len(words) - 1)
        frontier = next_frontier
    if len(words) != 24:
        raise RuntimeError(f"expected 24 single-qubit Cliffords, found {len(words)}")
    return tuple(words), tuple(mats)


CLIFFORD_WORDS, CLIFFORD_MATRICES = _enumerate_single_qubit_cliffords()


@dataclass(frozen=True)
class BondGate:
    """A two-qubit gate acting on sites ``site`` and ``site + 1``.

    Attributes:
        site: Left site of the bond.
        unitary: 4x4 unitary in the basis ordering |site, site+1>.
        primitives: Clifford primitives ``(name, qubit, qubit2)`` implementing the gate
            with the stabiliser simulator; empty for the Haar ensemble.
    """

    site: int
    unitary: ComplexMatrix
    primitives: tuple[Primitive, ...]


@dataclass(frozen=True)
class CircuitRandomness:
    """Shared randomness of one trajectory.

    Attributes:
        n_sites: Number of qubits L.
        n_layers: Number of brickwork layers T.
        ensemble: Gate ensemble name.
        gates: ``gates[t]`` lists the bond gates of layer ``t`` in increasing site order.
        meas_u: Uniform variates of shape (T, L) deciding whether a site is measured.
        outcome_u: Uniform variates of shape (T, L) selecting the Born-rule outcome.
    """

    n_sites: int
    n_layers: int
    ensemble: str
    gates: tuple[tuple[BondGate, ...], ...]
    meas_u: NDArray[np.float64]
    outcome_u: NDArray[np.float64]


def haar_unitary(rng: np.random.Generator) -> ComplexMatrix:
    """Draw a 4x4 Haar-random unitary via the phase-corrected QR decomposition.

    Args:
        rng: Random number generator.

    Returns:
        A 4x4 unitary matrix distributed according to the Haar measure on U(4).
    """
    ginibre = (rng.standard_normal((4, 4)) + 1j * rng.standard_normal((4, 4))) / np.sqrt(2.0)
    q_mat, r_mat = np.linalg.qr(ginibre)
    diag = np.diag(r_mat)
    return q_mat * (diag / np.abs(diag))[np.newaxis, :]


def _clifford_bond(rng: np.random.Generator, site: int) -> BondGate:
    """Sample a locally dressed CNOT on ``site`` and ``site + 1``."""
    idx = rng.integers(0, 24, size=4)
    wa, wb, wc, wd = (CLIFFORD_WORDS[k] for k in idx)
    ma, mb, mc, md = (CLIFFORD_MATRICES[k] for k in idx)
    unitary = np.kron(mc, md) @ _CNOT @ np.kron(ma, mb)
    primitives: list[Primitive] = []
    primitives += [(g, site, -1) for g in wa]
    primitives += [(g, site + 1, -1) for g in wb]
    primitives.append(("CX", site, site + 1))
    primitives += [(g, site, -1) for g in wc]
    primitives += [(g, site + 1, -1) for g in wd]
    return BondGate(site=site, unitary=unitary, primitives=tuple(primitives))


def sample_randomness(
    n_sites: int, n_layers: int, ensemble: str, seed: int, trajectory: int
) -> CircuitRandomness:
    """Sample the circuit and the measurement record of one trajectory.

    Args:
        n_sites: Number of qubits L (at least 4).
        n_layers: Number of brickwork layers T.
        ensemble: ``"haar"`` or ``"clifford"``.
        seed: Experiment seed.
        trajectory: Trajectory index within the seed.

    Returns:
        The shared randomness used by all simulators.

    Raises:
        ValueError: If the ensemble or the sizes are invalid.
    """
    if ensemble not in _ENSEMBLE_CODE:
        raise ValueError(f"unknown ensemble {ensemble!r}")
    if n_sites < 4 or n_layers < 1:
        raise ValueError("need n_sites >= 4 and n_layers >= 1")
    rng = np.random.default_rng([_SEED_TAG, _ENSEMBLE_CODE[ensemble], seed, trajectory, n_sites, n_layers])
    gates: list[tuple[BondGate, ...]] = []
    for layer in range(n_layers):
        layer_gates: list[BondGate] = []
        for site in range(layer % 2, n_sites - 1, 2):
            if ensemble == "haar":
                layer_gates.append(BondGate(site=site, unitary=haar_unitary(rng), primitives=()))
            else:
                layer_gates.append(_clifford_bond(rng, site))
        gates.append(tuple(layer_gates))
    meas_u = rng.random((n_layers, n_sites))
    outcome_u = rng.random((n_layers, n_sites))
    return CircuitRandomness(
        n_sites=n_sites,
        n_layers=n_layers,
        ensemble=ensemble,
        gates=tuple(gates),
        meas_u=meas_u,
        outcome_u=outcome_u,
    )
