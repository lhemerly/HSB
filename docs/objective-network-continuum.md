# Objective cycle vessel refinement

The synthetic `objective_active_cycle` fixture accepts
`HEART_OBJECTIVE_VESSEL_CELLS` in the range 8–128, defaulting to 8. This
configures the existing 1D vessel discretization and records the chosen cell
count; it does not change solver acceptance rules. For example:

```sh
HEART_OBJECTIVE_VESSEL_CELLS=64 \
HEART_OBJECTIVE_DISPLACEMENT_TOLERANCE=1e-16 \
HEART_OBJECTIVE_STEP_VELOCITY_TOLERANCE=5e-9 \
cargo +1.88.0 run --release -p hemo-coupling --features p2-fsi-circulation \
  --example objective_active_cycle -- /tmp/heart-64-cells.json 256
```

A separately implemented staggered-grid reference solves the **linearized**
1D mass and momentum equations, coupled to the fixture's time-varying
compartment laws. It uses RK4 and the recorded, piecewise-linear 3D source
waveform from each coupled run, rather than the network's accepted substeps.
Its 1024-to-2048-cell differences were about 0.038% for pressure variation and
0.040% for flow relative to the finest sampled peaks; halving the finest time
step changed both by less than 0.001%. An independent harmonic-wave test with
the same vessel and resistance parameters passed its 0.5% pressure and flow
limits and showed decreasing error under refinement. In the reference, sampled
pressure strain was about 0.040% and sampled Mach number about 0.059%; these
small values motivate the linearized comparison but do not bound its error
against the nonlinear equations.

All runs below used 256 outer steps, an 8 ms accelerated activation period,
a 5e-9 m/s transfer mismatch bound and a 1e-16 m FSI displacement tolerance.
Pressure and flow are averaged over eight common vessel regions before
comparison. The maximum difference over all sampled times and regions is
normalized by the corresponding reference peak: pressure **variation from the
reference pressure**, or absolute flow. Each reference uses its own run's
recorded source waveform.

| Vessel cells | Pressure variation difference | Flow difference |
| --- | ---: | ---: |
| 8 | 20.75% | 21.23% |
| 16 | 9.00% | 11.35% |
| 32 | 2.86% | 3.67% |
| 64 | 0.65% | 0.83% |
| 128 | 0.13% | 0.15% |

The source waveforms differed from the 8-cell case by at most about 3.1e-7 of
its peak source magnitude. Independent discrete network replay, interface-work
and endpoint audits passed for the higher-resolution runs. The default 8-cell
physical observations were unchanged by adding the option, and out-of-range
counts were rejected.

These results demonstrate sensitivity to vessel resolution for this fixture;
they do not establish a pointwise error bound, nonlinear continuum accuracy,
physiological unit provenance, anatomical validity or clinical accuracy. The
strict objective-interface correction failure also remains open. The
[validation record](../../validation/objective-network-continuum-v1/run.json)
contains all runs, reference trajectories, checks, source snapshots and
comparison scripts.

A subsequent [nonlinear vessel reference](objective-network-nonlinear-reference.md)
checks the same resolution series without relying on the linearized tube model.
It still uses the recorded 3D source and does not independently solve the full
coupled FSI problem.
