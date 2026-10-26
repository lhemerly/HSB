# Direct numerical flow checkpoint

The experimental `hemo-solver-3d` crate implements a D3Q19 lattice-Boltzmann
solver with CPU and optional hardware Vulkan execution. It uses SI inputs and
single-precision lattice calculations. A trial produces a separate state; the
caller explicitly accepts or rejects it. Cancellation and failed trials preserve
the committed state. Acceptance checks mass drift and Mach number; scenario
accuracy is checked separately by the benchmark drivers.

This is a research prototype. Its grids are Cartesian and its boundaries are
periodic or stationary planar walls. It does not yet solve anatomical inlet or
outlet pressure conditions, moving walls, coupled circulation, or fluid-structure
interaction. It is not integrated into the clinical/API workflow and is not a
clinically validated solver.

## Synthetic analytical checks

The [frozen plan](direct-flow-benchmark-plan.md) tests a transient, force-driven
planar channel and a periodic shear wave at three grid resolutions, plus a
nonuniform one-step comparison and fixed-grid time sensitivity. The channel uses
periodic streamwise and spanwise directions; its imposed pressure gradient is a
body force, not a solved inlet/outlet boundary. All declared gates passed on
both CPU and the AMD Radeon RX 6600 XT Vulkan device. Relative velocity L2 errors
are shown below; `N` is cells per axis.

| Case and backend | N=8 | N=16 | N=32 |
| --- | ---: | ---: | ---: |
| Channel CPU | 1.639% | 0.416% | 0.105% |
| Channel Vulkan | 1.639% | 0.416% | 0.104% |
| Shear CPU | 9.988% | 2.511% | 0.629% |
| Shear Vulkan | 9.988% | 2.511% | 0.629% |

The fine-grid channel flow error was 0.0115% on CPU and 0.0069% on Vulkan.
The [results](evidence/direct-flow-channel-shear-results.json) and
[independent audit](evidence/direct-flow-channel-shear-audit.json) preserve the
fixed gates, raw-array reconstruction and independent one-step comparison. The
shear case does not validate nonlinear advection.

In the initial single-run N=32 channel observation, the four-thread CPU child
took 3.164 s and the Vulkan child 0.164 s end to end; the GPU timestamp was
0.080 s. These are measurements of one small synthetic problem on this machine,
not a general speedup or real-time claim. Device-wide GPU memory sampling also
includes other workloads. The [measurement addendum](direct-flow-benchmark-measurement-addendum.md)
records the host timing and memory instrumentation.

## Failed nonlinear pressure refinement

The separate [Beltrami plan](direct-flow-beltrami-plan.md) tests a periodic,
three-component nonlinear flow and its pressure variation. The fine-grid
velocity and pressure errors individually meet their bounds, but the plan also
requires pressure error to decrease at every refinement. It **fails** on both
backends because the N=16 pressure error is worse than N=8.

| Backend and relative L2 error | N=8 | N=16 | N=32 |
| --- | ---: | ---: | ---: |
| Velocity CPU | 7.381% | 1.818% | 0.452% |
| Pressure CPU | 3.986% | 4.897% | 1.301% |
| Velocity Vulkan | 7.381% | 1.818% | 0.452% |
| Pressure Vulkan | 3.986% | 4.927% | 1.281% |

The [results](evidence/direct-flow-beltrami-results.json) and
[independent audit](evidence/direct-flow-beltrami-audit.json) retain the failure.
The post-failure [pressure trace](direct-flow-pressure-diagnostic-plan.md) finds
oscillation consistent with the predicted lattice acoustic period. That is an
exploratory correlation, not proof of cause or a correction; the gate remains
failed. Pressure here is derived from the lattice equation of state and compared
after removal of its mean.

## Verification and next steps

The [build record](evidence/direct-flow-build-checks.json) records 15 successful
commands: formatting, CPU and GPU tests and Clippy on Rust 1.88 and 1.99,
explicit GPU hardware tests on both, a workspace check, and release builds.
The [CPU-only check](evidence/direct-flow-cpu-only-checks.json) verifies that
the default CPU build has no GPU runtime dependency and rejects an explicit
Vulkan request. Independent replay checks show the current build reproduces
the earlier [channel/shear](evidence/direct-flow-channel-replay.json) and
[Beltrami](evidence/direct-flow-beltrami-replay.json) numerical arrays bit for
bit, including the failed gate. The drivers now return a failing exit status
when declared gates fail; the earlier result and exit behavior are preserved.

The immediate scientific task is to investigate pressure convergence and pass
the frozen nonlinear benchmark, then broaden boundary, geometry and reference
validation before coupling to the existing 0D/1D circulation. Rich failed-state
diagnostics, atomic multiphysics coordination, energy exchange and moving-wall
validation are also missing. The full numerical records, source snapshots,
logs and executables are in the private direct-flow checkpoint release.
