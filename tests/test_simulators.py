"""Fast correctness tests: the three simulators must agree on shared randomness."""

from __future__ import annotations

import numpy as np
import pytest

from mps_truncation_probe import (
    MixedCanonicalMPS,
    StabilizerState,
    gf2_rank,
    sample_randomness,
    simulate_exact,
    simulate_mps,
    simulate_stabilizer,
)
from mps_truncation_probe.exact import bipartite_entropy_bits
from mps_truncation_probe.gates import CLIFFORD_MATRICES, CLIFFORD_WORDS, haar_unitary


def test_single_qubit_clifford_group_has_24_elements() -> None:
    assert len(CLIFFORD_WORDS) == 24
    for mat in CLIFFORD_MATRICES:
        assert np.allclose(mat.conj().T @ mat, np.eye(2), atol=1e-10)


def test_haar_unitary_is_unitary() -> None:
    rng = np.random.default_rng(1)
    for _ in range(5):
        u = haar_unitary(rng)
        assert np.allclose(u.conj().T @ u, np.eye(4), atol=1e-10)


def test_randomness_is_reproducible_and_seed_dependent() -> None:
    a = sample_randomness(6, 8, "haar", seed=0, trajectory=0)
    b = sample_randomness(6, 8, "haar", seed=0, trajectory=0)
    c = sample_randomness(6, 8, "haar", seed=1, trajectory=0)
    assert np.array_equal(a.meas_u, b.meas_u)
    assert np.allclose(a.gates[0][0].unitary, b.gates[0][0].unitary)
    assert not np.array_equal(a.meas_u, c.meas_u)


@pytest.mark.parametrize("p", [0.0, 0.2, 0.5])
def test_mps_matches_exact_without_truncation(p: float) -> None:
    rand = sample_randomness(8, 12, "haar", seed=3, trajectory=1)
    exact = simulate_exact(rand, p)
    mps = simulate_mps(rand, p, chi_cap=256)
    assert np.allclose(exact.cut_entropies, mps.cut_entropies, atol=1e-10)
    assert mps.total_discard < 1e-20


@pytest.mark.parametrize("p", [0.0, 0.25, 0.5])
def test_stabilizer_matches_exact_on_clifford_circuits(p: float) -> None:
    rand = sample_randomness(8, 12, "clifford", seed=2, trajectory=0)
    exact = simulate_exact(rand, p)
    assert simulate_stabilizer(rand, p) == pytest.approx(exact.entropy, abs=1e-9)


def test_mps_statevector_matches_exact_state() -> None:
    rand = sample_randomness(6, 6, "haar", seed=5, trajectory=0)
    exact = simulate_exact(rand, 0.1)
    state = MixedCanonicalMPS(6, chi_cap=64)
    for layer in range(rand.n_layers):
        for gate in rand.gates[layer]:
            state.apply_gate(gate.site, gate.unitary)
        for site in range(5, -1, -1):
            if rand.meas_u[layer, site] < 0.1:
                state.measure_z(site, float(rand.outcome_u[layer, site]))
    overlap = abs(np.vdot(exact.final_state, state.to_statevector()))
    assert overlap == pytest.approx(1.0, abs=1e-9)


def test_bell_pair_and_product_state_entropies() -> None:
    bell = np.zeros(4, dtype=np.complex128)
    bell[0] = bell[3] = 1 / np.sqrt(2)
    assert bipartite_entropy_bits(bell.reshape(2, 2), 1, 2) == pytest.approx(1.0)
    product = np.zeros(4, dtype=np.complex128)
    product[0] = 1.0
    assert bipartite_entropy_bits(product, 1, 2) == pytest.approx(0.0)


def test_stabilizer_entropy_of_bell_pair() -> None:
    state = StabilizerState(2)
    state.apply("H", 0)
    state.apply("CX", 0, 1)
    assert state.entropy_bits(1) == pytest.approx(1.0)
    assert gf2_rank(np.array([[1, 0], [0, 1]], dtype=bool)) == 2


def test_measurement_probabilities_are_born_rule() -> None:
    state = MixedCanonicalMPS(2, chi_cap=4)
    state.apply_gate(0, np.kron(np.array([[1, 1], [1, -1]]) / np.sqrt(2), np.eye(2)).astype(np.complex128))
    # |+>|0>: measuring qubit 0 must give outcome 0 for u < 1/2 and 1 otherwise
    assert state.measure_z(0, 0.3) == 0
    assert state.measure_z(0, 0.3) == 0
    other = MixedCanonicalMPS(2, chi_cap=4)
    other.apply_gate(0, np.kron(np.array([[1, 1], [1, -1]]) / np.sqrt(2), np.eye(2)).astype(np.complex128))
    assert other.measure_z(0, 0.7) == 1
