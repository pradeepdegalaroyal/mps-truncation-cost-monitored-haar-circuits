# Research gap: classical cost of simulating measurement-induced entanglement transitions

## Summary of the state of the art

Monitored quantum circuits interleave unitary gates with projective measurements. When the
measurement rate per site and layer, p, is small, the steady-state half-chain entanglement entropy
is volume-law; above a critical rate p_c it becomes area-law. This measurement-induced phase
transition (MIPT) was identified in random-circuit models by Skinner, Ruhman and Nahum (2019)
[DOI 10.1103/PhysRevX.9.031009] and, with stabiliser (Clifford) dynamics that can be simulated
in polynomial time, by Li, Chen and Fisher (2019) [DOI 10.1103/PhysRevB.100.134306]. Jian, You,
Vasseur and Ludwig (2020) [DOI 10.1103/PhysRevB.101.104302] map the Haar-random case to a
two-dimensional statistical-mechanics model, and Gullans and Huse (2020)
[DOI 10.1103/PhysRevLett.125.070606] show that a single reference qubit gives a scalable order
parameter for the same transition.

The classical-simulability view has become central. Bejan, McLauchlan and Beri (2024)
[DOI 10.1103/PRXQuantum.5.030332] argue that measurement-induced transitions are transitions in
classical simulability, and that Clifford dynamics are easy to simulate, so magic is needed for
hardness. Magni and Turkeshi (2025) [DOI 10.22331/q-2025-12-24-1956] locate the breakdown of
classical simulability in doped Clifford circuits, and Decross et al. (2025)
[DOI 10.1103/PhysRevX.15.021052] study the computational power of random circuits in arbitrary
geometries. On the tensor-network side, the matrix product state (MPS) is the standard classical
representation of weakly entangled states (Schollwock, 2011, [DOI 10.1016/j.aop.2010.09.012]); Vidal
(2003) [DOI 10.1103/PhysRevLett.91.147902] showed that the cost of time-evolving block decimation
(TEBD) grows exponentially with the entanglement it must represent. Tang and Zhu (2020)
[DOI 10.1103/PhysRevResearch.2.013022] used MPS and TEBD to map a volume-to-area transition in a
measured Bose-Hubbard chain, and Liu, Jian and Zhang (2026)
[DOI 10.1088/1361-648X/ae6a58] review the noisy and monitored setting.

Recent work also probes the transition through finite-size and non-entanglement observables:
quantum conditional mutual information with finite-size scaling (Otsuka, Seki and Yunoki, 2025,
[DOI 10.1103/th2c-pdpw]), localizable entanglement (Manna, Lakshminarayan and Madhok, 2026,
[DOI 10.1103/81zs-jht1]), and forced versus Born-rule outcomes, where postselection changes the
universality class (Nambi et al., 2026, [DOI 10.1103/gx2q-9xz1]). Feng, Cote, Kourtis and Skinner
(2026) [DOI 10.1038/s42005-025-02443-0] observe the transition in an experiment-oriented circuit
with Haar-random gates.

## Related work table

| Paper (year) | Role | What it does | What it does not cover |
|---|---|---|---|
| Skinner, Ruhman, Nahum (2019), DOI 10.1103/PhysRevX.9.031009 | landmark | Defines the entangling and disentangling phases of measured dynamics and the critical rate p_c | No classical cost of simulating the dynamics |
| Li, Chen, Fisher (2019), DOI 10.1103/PhysRevB.100.134306 | landmark | Stabiliser simulation of Clifford hybrid circuits up to 512 qubits; volume-law and area-law phases | Stabiliser dynamics are polynomially simulable, so the cost of generic (non-Clifford) simulation is not addressed |
| Jian, You, Vasseur, Ludwig (2020), DOI 10.1103/PhysRevB.101.104302 | landmark | Replica statistical-mechanics mapping of Haar-random monitored circuits | Analytic; no bond-dimension or MPS cost |
| Gullans, Huse (2020), DOI 10.1103/PhysRevLett.125.070606 | landmark | Reference-qubit entropy as a scalable order parameter | Probes entanglement only, not the simulation cost |
| Vidal (2003), DOI 10.1103/PhysRevLett.91.147902 | landmark (method) | TEBD; cost exponential in the entanglement | Does not treat measured dynamics |
| Schollwock (2011), DOI 10.1016/j.aop.2010.09.012 | review (method) | Review of the MPS and DMRG framework | No monitored dynamics |
| Nahum, Vijay, Haah (2018), DOI 10.1103/PhysRevX.8.021014 | landmark | Operator spreading in Haar-random unitary circuits | No measurements |
| Tang, Zhu (2020), DOI 10.1103/PhysRevResearch.2.013022 | adjacent (MPS on MIPT) | MPS and TEBD map a measured Bose-Hubbard MIPT and a logarithmic point | Uses entanglement as the only diagnostic; does not compare MPS cost against an exact reference on shared trajectories |
| Bejan, McLauchlan, Beri (2024), DOI 10.1103/PRXQuantum.5.030332 | recent | MIPTs as transitions in classical simulability; magic transitions in Clifford+T circuits | Qualitative link; no measured truncation cost |
| Magni, Turkeshi (2025), DOI 10.22331/q-2025-12-24-1956 | recent | Breakdown of classical simulability in doped Clifford circuits | Qudit ensemble; no MPS cost |
| Decross et al. (2025), DOI 10.1103/PhysRevX.15.021052 | recent | Computational power of random circuits in arbitrary geometries | Unitary sampling task, not monitored dynamics |
| Otsuka, Seki, Yunoki (2025), DOI 10.1103/th2c-pdpw | recent | Finite-size scaling of conditional mutual information for the MIPT (Clifford) | Probe is an entanglement quantity; no classical-cost probe |
| Sun, von Keyserlingk, Lamacraft (2026), DOI 10.1103/b3s8-y1wb | recent | Quantum inference and hidden Markov models with measurement-induced transitions | Theory of inference; no simulation cost |
| Liu, Jian, Zhang (2026), DOI 10.1088/1361-648X/ae6a58 | review | Review of noisy monitored circuits, entanglement structure and noise-induced transitions | Does not treat the classical cost of simulation |
| Hamazaki et al. (2026), DOI 10.1093/ptep/ptag055 | review | Introduction to monitored systems, trajectories and phases | Review, no computational-cost analysis |
| Nambi et al. (2026), DOI 10.1103/gx2q-9xz1 | recent | Postselection alters the universality class of the MIPT | Forced measurements; no MPS analysis |
| Manna et al. (2026), DOI 10.1103/81zs-jht1 | recent | Localizable entanglement as an order parameter with finite-size scaling | Operational entanglement measure; no simulation cost |
| Hoke et al. (2023), DOI 10.1038/s41586-023-06505-7 | adjacent (experiment) | Measurement-induced entanglement and teleportation on a noisy processor | Experiment; no classical-simulation cost |
| Tarabunga, Tirrito (2025), DOI 10.1038/s41534-025-01104-y | adjacent | Magic transitions in measurement-only circuits, mapped to a classical model | Measurement-only circuits; no MPS |
| Paviglianiti et al. (2025), DOI 10.1103/msm2-vmg7 | adjacent (method) | Iterative Clifford circuit renormalisation for nonstabiliser dynamics | Targets magic, not bond-dimension cost |

The table uses 18 papers from four roles (landmark, recent, review, adjacent), all returned by the
Scopus searches listed below or found through them.

## Gap

Three threads meet here. Recent work argues that MIPTs are transitions in classical
simulability (Bejan et al., 2024; Magni and Turkeshi, 2025). Landmark work gives the accepted
numerical benchmarks, the stabiliser reference and the Haar-random ensemble (Li et al., 2019;
Skinner et al., 2019; Jian et al., 2020). The reviews and the finite-size studies locate the
transition with entanglement-based observables (Liu et al., 2026; Otsuka et al., 2025; Manna et al.,
2026). What is missing is a quantitative test of whether the truncation cost of a bond-capped MPS,
the classical method that Vidal (2003) and Schollwock (2011) motivate, carries the same size-crossing
location as the entanglement it is meant to represent. Tang and Zhu (2020) used MPS for a MIPT but,
as far as their abstract shows, did not use the MPS truncation error itself as the observable.

**Gap statement.** For monitored Haar-random qubit chains with projective Z measurements, we ask
whether the local truncation cost of a bond-dimension-capped MPS, measured on the central bond,
has a size-crossing measurement rate that agrees with the crossing of the exact half-chain
entanglement entropy, when both are computed on identical trajectories and compared with a
stabiliser reference at larger sizes.

**Novelty (one sentence).** We use the central-bond discarded weight of a capped MPS as a
classical-cost probe of the MIPT and test its size-crossing against the exact entanglement crossing
on shared random trajectories. To our knowledge, the sources retrieved here do not do this.

**Feasibility on this machine.** Exact statevectors are feasible to L = 16 qubits; the MPS
simulator runs to L = 32 at bond caps 16 and 32; the stabiliser simulator runs to L = 128. These
sizes are simulation scale, not hardware scale.

## Hypotheses

- **H1 (agreement).** The size-crossing rate of the MPS truncation cost (bond cap chi = 32, pair
  L = 12 vs L = 16) agrees with the size-crossing rate of the exact half-chain entropy (pair
  L = 12 vs L = 16) to within 0.05 in p.
- **H2 (classical cost).** At fixed bond cap, the central-bond discarded weight grows with L for
  measurement rates below the transition and does not grow above it.
- **H0 (null).** The two crossings differ by more than 0.05, or the cost does not change sign.
  This would show that bond-capped MPS truncation error does not locate the transition at these sizes.

**Success metric.** |p_cross(MPS cost) - p_cross(entropy)| <= 0.05 for the pre-registered pair,
with bootstrap intervals over seeds reported; sign change of the L-difference of log10(discarded
weight) for H2.

## Literature searches (Scopus, run on 2026-12-19)

Command form: `python morning.py scopus "<query>" --sort <relevant|cited|recent> --count 20 --years <n>`.

1. "measurement-induced phase transition monitored quantum circuits" (relevant, 5 years): 20 results.
2. "matrix product state entanglement growth random circuits classical simulation" (relevant, 5 years): 0 results.
3. "classical simulability of quantum circuits tensor networks" (relevant, 5 years): 4 results.
4. "monitored random circuits tensor network simulation bond dimension" (relevant, 5 years): 1 result.
5. "entanglement transition random unitary circuits Haar measurements" (cited, 8 years): 9 results.
6. "many-body quantum chaos integrable spectral statistics review" (cited, 8 years): 0 results.
7. "measurement-driven entanglement transition hybrid quantum circuits" (cited, 10 years): 2 results.
8. "measurement-induced phase transition" (recent, 2 years): 25 results.
9. "time-evolving block decimation matrix product state truncation error entanglement" (relevant, 10 years): 0 results.
10. "stabilizer Clifford circuits measurements entanglement area law volume law" (relevant, 8 years): 5 results.
11. "efficient classical simulation of slightly entangled quantum computations" (cited, 30 years): 1 result.
12. "density-matrix renormalization group in the age of matrix product states" (cited, 30 years): 1 result.
13. "scalable probes of measurement-induced criticality" (cited, 10 years): 1 result.
14. "measurement-induced phase transitions in the dynamics of entanglement" (cited, 10 years): 10 results.
15. "tensor network simulation of monitored quantum circuits" (relevant, 6 years): 7 results.
16. "Haar random circuits entanglement growth operator spreading" (cited, 10 years): 1 result.

The brief files in `.brief/` (papers.md, papers.json) were screened and found to be
off-topic (photonics, DNA nanotechnology, hydrology), so they were not used for citations.
Results of the searches are appended to `.brief/scopus_extra.md`.
