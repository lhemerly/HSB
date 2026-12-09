# Centered voxel-flow research adapter

`hemo_solver_3d::voxel` exposes the centered D3Q19 experiment as a reusable
component. A `Domain` owns an immutable mask (`1` fluid, `0` solid) and a
validated Cartesian `Config`; masks are indexed x fastest, then y, then z.
All outer directions are periodic. A fluid link whose upstream cell is solid
uses stationary halfway bounce-back. The only body force is uniform and
x-directed. `Config::wall_y` must be false because the mask supplies the wall.

The adapter does not validate mask topology or anatomical fidelity. A mask can
vary in all three axes, but arbitrary masks do not acquire verified geometry,
pressure boundaries or clinical meaning. It has no moving walls, resolved
inlet/outlet pressure, multiphysics exchange or anatomical mesh conversion.
Rounded lattice weights still introduce small mass drift. The original
Beltrami pressure-refinement benchmark remains failed.

A separate [tetrahedral center map](tetra-voxel-map.md) can now generate a mask and sample fields from admitted volume geometry. The coarse public-case masks are fragmented and do not provide anatomical port boundaries.

## State and execution

`VoxelState::initialize` accepts dimensionless density ratios and SI velocity values for all
cells. `from_lattice_populations` imports ordinary f32 populations only when
the centered shift is exactly reversible; `from_shifted` restores a complete
centered state after checking its shape and values. The caller owns provenance
and serialization. `steps()` and `time_s()` distinguish solver steps from
physical time. `fields()` returns `Option<FluidCell>` for each lattice cell:
solid cells return `None`, and fluid density and velocity use SI units.

`trial_cpu` and optional `voxel::gpu::VoxelGpu::trial` create separate trial
states. The caller can inspect diagnostics and explicitly `commit` using Mach and
mass-drift limits; a rejected or cancelled trial leaves the committed state
unchanged. The cancellation callback must be an observation without external
side effects. A `Failure` includes its cause, completed trial steps, and a
failing cell when the CPU can identify one. GPU work is submitted in chunks of
at most 64 steps, with diagnostics checked after each chunk; a GPU failure
reports the last completed chunk and optional status flags, not an exact failing
step or cell. It does not return a partial diagnostic state.

The Vulkan adapter requires a hardware device and never silently falls back to
CPU or software Vulkan. Concurrent use of one adapter is rejected. Dedicated
tests destroy a logical GPU device before a trial, between setup and submission,
and after one chunk; those tests check failure reporting and committed-state
preservation. They do not prove recovery for every possible driver failure.

## Evidence and limits

The [fixed plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/voxel-flow-adapter-plan.md) reuses the three frozen circular
tube cases and adds a nonuniform mask with fluid/solid variation in all three
axes. Its [preflight](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/voxel-adapter-preflight.json) and
[independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/voxel-adapter-audit.json) verify every one-step
population against a separate f64 calculation, including 1,138 reflected links
and 217 periodic wrap links. CPU tube populations match the frozen specialized
CPU results bit for bit; Vulkan meets the declared comparisons against the
specialized Vulkan and f64 results. The fine tube velocity and flow errors
remain 3.77% and 3.61%, respectively. See the
[full results](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/voxel-adapter-results.json).

A separate [Taylor–Green plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/voxel-taylor-green-plan.md) tests pressure and
velocity on a distinct analytical vortex, repeated in the third dimension.
Both the original analytical initial velocity and a small continuity-adjusted
initial velocity passed the fixed CPU, Vulkan and f64 checks. For the unadjusted
case, CPU pressure errors at N=8,16,32 were 22.12%, 8.19%, 0.94%; velocity
errors were 9.97%, 2.51%, 0.63%. The pressure bound applies to the fine grid;
the coarse error is reported rather than hidden. Pressure also changed by
about 5.86% and 2.31% of the analytical pressure norm across the two fixed-grid
timestep/relaxation comparisons; those pressure differences were reported,
not gated. The [results](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/voxel-taylor-green-results.json) and
[independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/voxel-taylor-green-audit.json) retain both
initializations, all 30 runs and the pressure-sign and seed checks. Passing
this two-dimensional analytical field does not resolve the separate original
Beltrami failure or establish general three-dimensional pressure accuracy.
The [build binding](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/voxel-taylor-green-build-binding.json) ties the
benchmark executable and seed generator to the preserved sources and the
subsequent [two-toolchain checks](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/voxel-taylor-green-build-checks.json).
The updated [CPU-only check](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/voxel-taylor-green-cpu-only.json) also
confirms explicit rejection of a Vulkan request without GPU support.

The [build record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/voxel-adapter-build-checks.json) records the CPU,
GPU and actual hardware tests, formatting and Clippy on Rust 1.88 and 1.99,
plus a workspace check and CPU/GPU release builds. The
[CPU-only check](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/voxel-adapter-cpu-only.json) verifies its normal
dependency tree, exact CPU output and explicit Vulkan rejection. The
[replay record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/voxel-adapter-replay.json) confirms bit-for-bit
numerical results after the device-loss correction.

On one N=48 tube case, CPU and Vulkan process wall times were 1.35 s and 0.32 s;
the GPU timestamp was 0.068 s and explicitly allocated GPU buffers totaled
25,657,912 bytes. These are single local measurements, including process setup,
not a general speedup claim. Sampled VRAM is device-wide and can include other
workloads. Larger anatomical flow, accurate pressure, physical boundary ports,
interface energy balance, atomic multi-participant commit and clinical
validation remain future work.

## Read-only pressure and streaming observations

`voxel::observe` adds relative equation-of-state pressure with a caller-selected
fluid-mean or reference-density gauge. Solid cells have no pressure value. Its
periodic-plane observation sums the populations that will stream along open
fluid links in the next step; it handles diagonal neighbors, reflections and
the periodic wrap. The reported nominal volume rate divides mass rate by the
fixed density scale. These observations are not physical boundary ports or
pressure-flow power and do not establish a coupling law.

The [fixed plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/voxel-observation-plan.md) was exercised on saved synthetic
irregular-mask, Taylor–Green and circular-tube states. An independent scalar
link enumeration checked every plane, both orientations and both gauges before
and after one CPU and hardware Vulkan trial. All six checks passed; the maximum
pressure discrepancy was 2.78e-17 Pa and maximum slab mass-balance residual was
2.25e-21 kg. Each slab calculation reports its collision mass change separately
instead of assuming collision is exactly mass preserving in floating point.
The [audit record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/voxel-observations.json) preserves source and data
hashes, device identification, timings, memory measurements and per-case
results. The first attempted audit stopped while copying sources before any
simulation because the script path was absolute; the corrected run was saved
separately and completed. This bookkeeping validation does not resolve the
earlier Beltrami pressure failure or validate anatomical flow.
The [build checks](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/voxel-observation-build-checks.json) pass formatting,
CPU and GPU tests, actual hardware tests, Clippy on Rust 1.88 and 1.99, the
workspace check and CPU/GPU release builds.
