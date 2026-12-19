"""Matrix product state truncation cost as a probe of measurement-induced entanglement transitions.

The package simulates one-dimensional monitored brickwork qubit chains with three classical
methods: an exact statevector reference, a bond-dimension-capped matrix product state (MPS)
simulator, and a stabiliser-tableau simulator for Clifford circuits.
"""

from .analysis import bootstrap_crossing, first_downward_crossing, summarise_over_seeds
from .exact import ExactRun, simulate_exact
from .gates import ENSEMBLES, CircuitRandomness, sample_randomness
from .mps import MPSRun, MixedCanonicalMPS, simulate_mps
from .stabilizer import StabilizerState, gf2_rank, simulate_stabilizer

__all__ = [
    "ENSEMBLES",
    "CircuitRandomness",
    "ExactRun",
    "MPSRun",
    "MixedCanonicalMPS",
    "StabilizerState",
    "bootstrap_crossing",
    "first_downward_crossing",
    "gf2_rank",
    "sample_randomness",
    "simulate_exact",
    "simulate_mps",
    "simulate_stabilizer",
    "summarise_over_seeds",
]

__version__ = "1.0.0"
