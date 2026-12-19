# Matrix product state truncation cost as a probe of measurement-induced entanglement transitions

[![License: MIT](https://img.shields.io/badge/license-MIT-black.svg)](LICENSE)
[![Python 3.11](https://img.shields.io/badge/python-3.11-black.svg)](pyproject.toml)
[![CI](https://github.com/pradeepdegalaroyal/mps-truncation-cost-monitored-haar-circuits/actions/workflows/ci.yml/badge.svg)](.github/workflows/ci.yml)

## Research question

Monitored quantum circuits interleave random unitary gates with projective measurements. Above a
critical measurement rate the steady-state half-chain entanglement entropy of the circuit collapses
from a volume law to an area law: the measurement-induced phase transition (MIPT). A matrix product
state (MPS) with a capped bond dimension is the standard classical representation of weakly entangled
one-dimensional states, and its local truncation error is, in principle, a direct classical-cost
signature of that same collapse. **Does the truncation cost of a bond-capped MPS locate the MIPT at
the same measurement rate as the exact half-chain entanglement entropy it is meant to approximate?**

**One-line answer.** On the sizes reachable by exact simulation (L = 6 to 16 qubits), the MPS
truncation-cost crossing and the exact-entropy crossing do **not** agree within the pre-registered
tolerance: the pre-registered pair itself failed to resolve an exact-entropy crossing, and the
nearest resolvable pairs disagree by far more than 0.05 in measurement rate — a negative result for
the hypothesis that bond-capped truncation cost is a size-robust probe of the transition at these
small sizes.

## What is new here

- Uses the central-bond **discarded weight** of a bond-capped MPS, not the entropy, as the classical
  cost probe of the MIPT, and tests its size-crossing against the exact entropy crossing on shared
  random trajectories (common random numbers), which the retrieved literature on MPS simulation of
  monitored dynamics does not report.
- Runs three simulators (exact statevector, mixed-canonical MPS, stabiliser tableau) on *identical*
  circuits and measurement records, so every comparison removes trajectory-to-trajectory noise rather
  than only ensemble-average noise.
- Extends the stabiliser reference to L = 128 qubits and the MPS probe to L = 32 qubits on a laptop,
  with a time-convergence check and a bond-cap ablation (chi = 16 vs 32), all resumable in
  independently cached chunks.

## Motivation

The EPSRC programme theme this project targets is the boundary between classical and quantum
simulability of many-body dynamics: tensor-network methods, monitored and measurement-driven
dynamics, and the statistical mechanics of chaotic circuits. The MIPT is the sharpest known example
of that boundary changing with a single tunable parameter, and the MPS truncation cost is the
natural classical-computation-side observable to test against it.

## Research gap and hypotheses

Full related-work table (18 papers across landmark, recent, review and adjacent roles) and Scopus
search log: [`docs/RESEARCH_GAP.md`](docs/RESEARCH_GAP.md).

The transition was identified in Haar-random monitored circuits by Skinner, Ruhman and Nahum (2019,
DOI [10.1103/PhysRevX.9.031009](https://doi.org/10.1103/PhysRevX.9.031009)) and in polynomially
simulable stabiliser (Clifford) circuits by Li, Chen and Fisher (2019, DOI
[10.1103/PhysRevB.100.134306](https://doi.org/10.1103/PhysRevB.100.134306)). Recent work argues that
MIPTs are, at heart, transitions in classical simulability (Bejan, McLauchlan and Beri, 2024, DOI
[10.1103/PRXQuantum.5.030332](https://doi.org/10.1103/PRXQuantum.5.030332); Magni and Turkeshi, 2025,
DOI [10.22331/q-2025-12-24-1956](https://doi.org/10.22331/q-2025-12-24-1956)). Tang and Zhu (2020, DOI
[10.1103/PhysRevResearch.2.013022](https://doi.org/10.1103/PhysRevResearch.2.013022)) used MPS and
time-evolving block decimation (TEBD) to map a related transition, but used entanglement, not
truncation error, as the diagnostic. This project asks whether the TEBD truncation cost that Vidal
(2003, DOI [10.1103/PhysRevLett.91.147902](https://doi.org/10.1103/PhysRevLett.91.147902)) showed
grows with entanglement in fact tracks the MIPT's size-crossing in measurement rate.

**H1 (agreement).** The size-crossing rate of the MPS truncation cost (bond cap chi = 32, pair
L = 12 vs L = 16) agrees with the size-crossing rate of the exact half-chain entropy (same pair) to
within 0.05 in measurement rate p.
**H2 (classical cost).** At fixed bond cap, the central-bond discarded weight grows with L below the
transition and does not grow above it.
**H0 (null).** The two crossings differ by more than 0.05, or the cost does not change sign with L.

## Method

One-dimensional brickwork circuits of L qubits, open boundaries, with projective Z measurements at
rate p per site per layer and Born-rule outcomes, run for T = 4L layers. Two gate ensembles: Haar
(primary) and a dressed-controlled-NOT (CNOT) Clifford ensemble (ablation and literature reference).
Four simulators share the same random circuit and measurement record for every rate p (common random
numbers): an exact statevector (L = 6 to 16, ground truth), a mixed-canonical MPS with bond cap chi
(L = 8 to 32, chi = 16 or 32, the method under test), a stabiliser tableau (L = 16 to 128, the
standard reference for Clifford dynamics), and the MPS run on the Clifford ensemble (ablation,
L = 8 to 20). Full method, validation numbers and compute budget:
[`docs/METHOD.md`](docs/METHOD.md).

```mermaid
%%{init: {'theme': 'base', 'themeVariables': {'primaryColor': '#ffffff', 'primaryTextColor': '#000000', 'primaryBorderColor': '#000000', 'lineColor': '#000000', 'secondaryColor': '#ffffff', 'tertiaryColor': '#ffffff', 'background': '#ffffff', 'noteBkgColor': '#ffffff', 'noteTextColor': '#000000', 'actorBkg': '#ffffff', 'actorBorder': '#000000', 'actorTextColor': '#000000', 'signalColor': '#000000', 'signalTextColor': '#000000', 'labelBoxBkgColor': '#ffffff', 'labelTextColor': '#000000', 'clusterBkg': '#ffffff', 'clusterBorder': '#000000'}}}%%
flowchart LR
    classDef bw fill:#ffffff,stroke:#000000,color:#000000,stroke-width:2px;
    R["Shared random<br/>circuit and<br/>measurement record"]
    subgraph CLASSICAL[" "]
        direction TB
        M1["<b>Classical-cost lane</b><br/>Matrix product state (MPS)<br/>bond cap chi = 16, 32"]
        M2["Central-bond discarded<br/>weight (cost probe)"]
        M1 --> M2
    end
    subgraph REFERENCE[" "]
        direction TB
        E1["<b>Reference lane</b><br/>Exact statevector<br/>L up to 16"]
        E2["Half-chain entanglement<br/>entropy"]
        S1["Stabiliser tableau<br/>L up to 128, Clifford only"]
        E1 --> E2
    end
    EVAL["Size-crossing estimator<br/>bootstrap over 5 seeds"]
    R --> M1
    R --> E1
    R --> S1
    M2 --> EVAL
    E2 --> EVAL
    S1 --> EVAL
    classDef bw fill:#ffffff,stroke:#000000,color:#000000,stroke-width:2px;
    class R,M1,M2,E1,E2,S1,EVAL bw;
```

## System architecture

![Monitored-circuit simulation and truncation-cost probe](docs/architecture.png)

Editable source: [docs/architecture.drawio](docs/architecture.drawio) (open it in draw.io).

## Results

All numbers below are copied from `results/*.csv` and `results/*.json`; none is invented. Mean over
five seeds (three trajectories per seed, 15 trajectories per cell); standard deviation in brackets.

**Crossing estimates (size-crossing of the mean against measurement rate p, 95% bootstrap
interval).**

| Observable | Size pair | p_cross | 95% CI |
|---|---|---|---|
| Exact half-chain entropy (Haar) | L = 8 vs 10 | 0.131 | [0.040, 0.150] |
| Exact half-chain entropy (Haar) | L = 12 vs 14 | 0.073 | [0.044, 0.280] |
| Exact half-chain entropy (Haar) | L = 14 vs 16 | not resolved (NaN) | [0.035, 0.472] |
| MPS central-bond cost, chi = 32 (Haar) | L = 12 vs 16 | 0.394 | [0.307, 0.462] |
| MPS central-bond cost, chi = 32 (Haar) | L = 24 vs 32 | 0.007 | [0.002, 0.011] |
| Stabiliser entropy, Clifford reference | L = 16 vs 32 | 0.141 | [0.112, 0.275] |
| Stabiliser entropy, Clifford reference | L = 64 vs 128 | 0.250 | [0.143, 0.275] |

**Pre-registered primary comparison (fixed before the full run; `results/summary.json`).** The exact
sizes (6, 8, 10, 12, 14, 16) do not include a direct (12, 16) pair, so the crossing estimator used the
nearest available pair, L = 14 vs 16, which did not resolve a crossing (the entropy difference never
settles to a stable sign over the rate grid with only 5 seeds). The MPS probe at chi = 32 for the
same (12, 16) pair crosses at p = 0.394. **H1 is not supported**: the comparison that was
pre-registered could not be completed on the exact side, and the nearest resolvable exact crossing
(L = 12 vs 14, p = 0.073) differs from the MPS crossing by 0.32 in p, far above the 0.05 tolerance.

**H2 (classical cost grows with size below the transition).** Figure 2 and
`results/mps_truncation_cost.csv` show the central-bond discarded weight increasing with L at low p
(for example at p = 0.1, chi = 32) and collapsing toward machine precision above about p = 0.35 for
all sizes tested, consistent with H2, but the stabiliser crossing itself keeps shifting upward with L
(0.141 at L = 16/32, 0.168 at L = 32/64, 0.250 at L = 64/128), so even the large-size Clifford
reference has not converged in L at these sizes.

![Half-chain entanglement entropy against measurement rate for exact sizes L = 6 to 16](figures/fig1_entanglement_vs_rate.png)

*Entropy falls from a volume-law plateau to near zero as the measurement rate increases; larger
chains have a higher entropy plateau but the crossing point drifts with L (Table above).*

![MPS central-bond truncation cost against measurement rate, one panel per bond cap](figures/fig2_mps_cost_small_multiples.png)

*The truncation cost falls by many orders of magnitude once the measurement rate exceeds roughly
0.3-0.4, for both bond caps; the two panels are visually similar, showing weak sensitivity to the cap
at these sizes.*

![Heatmap of log10 central-bond discarded weight over size and measurement rate, chi = 32](figures/fig3_cost_heatmap_chi32.png)

*The cost is largest at low measurement rate and large L, and drops by roughly 20 to 30 orders of
magnitude by p = 0.5, with no sharp single-rate boundary visible across all L at this bond cap.*

![Stabiliser half-chain entropy for the Clifford reference, L = 16 to 128, with crossing markers](figures/fig4_clifford_entanglement_large_L.png)

*The entropy curves for larger L cross their neighbours at successively higher measurement rates,
showing the transition has not converged by L = 128 under this gate ensemble and boundary condition.*

![Crossing estimates with 95% bootstrap intervals for every observable and size pair](figures/fig5_crossing_estimates.png)

*Overlaying all crossing estimates: the MPS-cost crossings (Haar, chi = 16 and 32) and the exact
entropy crossings do not line up at a common rate, and the Clifford stabiliser crossings drift
upward with system size.*

## Discussion

The central result is negative at the pre-registered tolerance: on sizes reachable by exact
diagonalisation, the MPS truncation-cost crossing and the exact-entropy crossing are not close
enough, and the exact-entropy crossing itself is not even resolvable for the exact pre-registered
pair with only five seeds. Three explanations are consistent with the data. First, finite-size drift:
the stabiliser reference, which reaches much larger L than the exact method, shows the crossing
itself moving upward in p as L grows from 16 to 128, so a comparison anchored at L = 12 to 16 is not
yet in the asymptotic regime. Second, statistical resolution: five seeds and 21 rate points give wide
bootstrap intervals (commonly 0.1 to 0.4 in p), comparable to the claimed 0.05 tolerance, so the
pre-registered test was arguably under-powered for its own criterion. Third, the probe itself: the
central-bond discarded weight is a *local* quantity (one bond), while the half-chain entropy is
reported at the same cut but integrates the full singular-value spectrum; a local truncation cost and
a global entropy need not cross at the same rate even if both signal the same transition
qualitatively (H2's weaker, non-quantitative claim does hold).

## Limitations

- Exact diagonalisation stops at L = 16, so every exact-side crossing is a finite-size estimate.
- Only projective Z measurements with Born-rule outcomes and open boundaries are studied.
- The Clifford ensemble is a dressed-CNOT construction, not a Haar-uniform sample of the two-qubit
  Clifford group.
- Bond caps of 16 and 32 are the only ones tested; the probe is the cost at a fixed cap, not the cap
  needed for a fixed accuracy.
- Five seeds with three trajectories each (15 trajectories per cell) is small for a percentile
  bootstrap; the resulting intervals are wide, as the table above shows.

## Future work

On larger classical or quantum hardware, the exact-reference side could be extended past L = 16 with
a GPU state-vector simulator or sampled with a real device to obtain the half-chain entropy from
randomized measurements, closing the gap between the exact and stabiliser size ranges used here. A
natural next step for a tensor-network group is to repeat the comparison with a bond dimension chosen
adaptively to a fixed truncation-error target (rather than a fixed cap), which is closer to how
production matrix-product-state codes are run, and to test whether the local-bond cost or a
global entanglement-spectrum functional is the more size-robust probe.

## Reproducibility

```bash
pip install -r requirements.txt
python -m pytest                      # 18 tests, a few seconds
python experiments/run_all.py --quick # smoke run, under 1 minute, writes results/quick/
python experiments/run_all.py         # full study, 30 resumable chunks, ~2.7 hours on 6 worker processes
```

Hardware used: a Windows 11 laptop, 16 logical CPU threads, Python 3.11.9, NumPy-only (no GPU). The
full run above took 9577 s (about 2 hours 40 minutes) with 6 worker processes, one BLAS thread each,
and is resumable: interrupting and re-running skips every `results/chunks/*.json` measurement rate
already written. Seed: 0-4 (circuit and measurement randomness); bootstrap seed 20261219 (crossing
intervals).

## Project structure

```
src/mps_truncation_probe/   exact, mps, stabilizer, gates, analysis, sweeps, figures modules
experiments/run_all.py      single entry point (--quick for a smoke run)
tests/                      pytest unit tests for the simulators and the analysis functions
results/                    chunk cache, aggregated CSV/JSON tables, validation and summary
figures/                    PNG figures (200 dpi) generated from results/
docs/                       RESEARCH_GAP.md, METHOD.md, architecture.json
```

## Related work by the author

- [`pauli-vs-mps-noisy-kicked-ising-simulability`](https://github.com/pradeepdegalaroyal/pauli-vs-mps-noisy-kicked-ising-simulability) — a related classical-simulability comparison (Pauli propagation vs MPS) on noisy kicked-Ising dynamics, a different dynamical model and a different simulability question from the one studied here.
- [`sequential-mps-circuit-noise-susceptibility`](https://github.com/pradeepdegalaroyal/sequential-mps-circuit-noise-susceptibility) — studies noise amplification in sequential MPS-preparation circuits, a static-circuit question rather than the measurement-driven dynamical transition studied here.

## Citation

```bibtex
@software{chenchupradeep2026mpstruncationcost,
  author  = {Chenchupradeep, Degala},
  title   = {Matrix Product State Truncation Cost as a Probe of Measurement-Induced Entanglement Transitions in Monitored Qubit Chains},
  year    = {2026},
  version = {1.0.0},
  url     = {https://github.com/pradeepdegalaroyal/mps-truncation-cost-monitored-haar-circuits},
  license = {MIT}
}
```

MIT license (`LICENSE`). See also [`CITATION.cff`](CITATION.cff).
