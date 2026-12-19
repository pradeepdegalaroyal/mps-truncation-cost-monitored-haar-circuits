# Method

## Scope

The study simulates one-dimensional monitored brickwork circuits of L qubits with open boundaries.
Each layer applies two-qubit gates on the bonds of one parity, and then measures every qubit in the
Pauli Z basis with probability p, with Born-rule outcomes. The question is the classical cost of
simulation, not hardware behaviour: there is no device noise and no hardware model. The results are
statements about these classical simulations at the sizes listed below.

## Circuit ensembles

- **Haar ensemble.** Every bond gate is an independent Haar-random unitary on the two qubits, drawn
  from the unitary group U(4) by a phase-corrected QR decomposition of a complex Gaussian matrix.
- **Clifford ensemble (ablation and literature reference).** Each bond gate is a controlled-NOT
  (CNOT) dressed by single-qubit Clifford gates drawn uniformly from the 24-element single-qubit
  Clifford group on each qubit before and after the CNOT. This is the stabiliser ensemble of the
  measurement-induced transition literature. It is not uniform over the two-qubit Clifford group.
- **Time.** T = 4L brickwork layers per trajectory. A convergence check (below) shows that the
  results are unchanged within error bars at T = 2L and T = 6L.

## Simulators

| Simulator | Role | Sizes | Output |
|---|---|---|---|
| Exact statevector (2^L amplitudes) | Ground truth, classical brute force | L = 6 to 16 | Half-chain entropy S (bits) |
| Mixed-canonical matrix product state (MPS) with bond cap chi | Method under test | L = 8 to 32, chi = 16, 32 | Central-bond discarded weight; entropy; largest bond |
| Stabiliser tableau (Aaronson-Gottesman) | Standard quantum-circuit reference for Clifford dynamics | L = 16 to 128 | Half-chain entropy S (bits) |
| MPS on the Clifford ensemble | Ablation of the gate ensemble | L = 8 to 20, chi = 16, 32 | Central-bond discarded weight |

The MPS simulator stores the state in mixed-canonical form with an orthogonality centre. A
two-qubit gate is applied by contracting the two sites, applying the unitary, and taking a singular
value decomposition (SVD) that keeps at most chi singular values. The discarded weight of that update
is the sum of the squared discarded singular values divided by the total weight. Single-qubit Z
measurements use the exact Born probabilities of the centre tensor. Half-chain entropies are read
from the singular values of the centre tensor at the cut.

**Probe.** The truncation-cost probe is the mean relative discarded weight of the gate on the central
bond (sites L/2 - 1 and L/2), averaged over the gate applications in the second half of the run.
It is a local per-gate quantity, so it does not carry the factor-of-L growth that a total over all
gates would carry.

## Shared randomness and validity

All simulators run on the same circuit and the same measurement record. Each trajectory draws its
gates and its uniform variates from a seed that depends on (ensemble, seed, trajectory, L, T). A
measurement occurs at a site when its uniform variate is below p, so the same record is compared for
every p (common random numbers). Measurements are applied from the last site to the first in every
simulator.

Validation (`results/validation.json`): on L = 8, T = 16 trajectories, the MPS with cap 256 reproduces
the exact cut entropies to a maximum deviation of 2.6e-15 bits, and the stabiliser simulator reproduces
the exact half-chain entropy of the Clifford circuits to 4.4e-16 bits. At L = 8 the cap of 16 is exact
because the largest half-chain Schmidt rank is 16.

## Metrics, seeds and statistics

- Five seeds (0 to 4), three trajectories per seed: 15 trajectories per (simulator, size, bond cap,
  rate) cell. For each seed the trajectories are averaged first; the reported mean and standard
  deviation (sample, ddof = 1) are over the five seed means.
- Measurement rate grid: p = 0.000, 0.025, ..., 0.500 (21 values).
- **Size-crossing estimator.** For a pair of sizes (a, b), D(p) = f(b, p) - f(a, p), with f the
  mean half-chain entropy or log10 of the probe. The crossing is the first rate where D falls from
  positive to non-positive, located by linear interpolation. Intervals are 95% percentile bootstrap
  intervals over the five seeds (2000 resamples).
- **Pre-registered primary comparison (fixed before the full run).** The crossing of the exact
  entropy for L = 12 vs L = 16, and the crossing of the MPS probe at chi = 32 for L = 12 vs L = 16.
  Agreement is declared if the two points differ by at most 0.05 in p, which is two grid steps of
  0.025.

## Compute

- Hardware: a laptop with 16 logical CPU threads. The simulators are NumPy (CPU) code; no GPU is used,
  so the GPU memory limit does not apply. The sweep runs four worker processes with one basic linear
  algebra subprogram (BLAS) thread each, leaving the remaining cores to the candidate.
- Measured cost: one L = 32, T = 64 MPS trajectory at chi = 32 takes about 4.6 s on one thread. The
  full study (32 resumable chunks) was estimated at about 1.5 to 2 hours on four workers; the actual
  time is recorded in the console output of `experiments/run_all.py`.
- Memory: the exact simulator holds 2^16 complex amplitudes (about 1 MB); the MPS and stabiliser
  simulators are far smaller.
- Why this is enough: the primary crossings use L = 12 and 16; the time check
  (`results/time_convergence.csv`) shows the entropy and the probe agree within their error bars at
  T = 2L, 4L and 6L for the rates tested; the bond-cap comparison (16 and 32) and the Clifford reference up to
  L = 128 test the scaling claim directly. The seed count gives bootstrap intervals; the time check and
  the validation check guard against numerical and finite-time artefacts.

## Budget decisions

- The ablation (Clifford ensemble through the MPS) was capped at L = 20 rather than 24, to fit the
  compute budget on a shared laptop. The Haar MPS runs go to L = 32 and the Clifford stabiliser runs to L = 128.

## Limitations of the design

- Sizes are small: the exact method stops at L = 16, so the crossings are finite-size estimates and
  may drift with L.
- Only projective Z measurements and open boundaries are studied; the Clifford ensemble is a
  dressed-CNOT approximation to the Clifford group.
- Bond caps of 16 and 32 are the only ones tested; the probe measures truncation cost at a fixed cap,
  not the bond dimension needed for a fixed accuracy.
