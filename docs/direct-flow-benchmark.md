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

The [frozen plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/direct-flow-benchmark-plan.md) tests a transient, force-driven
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
The [results](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/direct-flow-channel-shear-results.json) and
[independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/direct-flow-channel-shear-audit.json) preserve the
fixed gates, raw-array reconstruction and independent one-step comparison. The
shear case does not validate nonlinear advection.

In the initial single-run N=32 channel observation, the four-thread CPU child
took 3.164 s and the Vulkan child 0.164 s end to end; the GPU timestamp was
0.080 s. These are measurements of one small synthetic problem on this machine,
not a general speedup or real-time claim. Device-wide GPU memory sampling also
includes other workloads. The [measurement addendum](direct-flow-benchmark-measurement-addendum.md)
records the host timing and memory instrumentation.

## Failed nonlinear pressure refinement

The separate [Beltrami plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/direct-flow-beltrami-plan.md) tests a periodic,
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

The [results](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/direct-flow-beltrami-results.json) and
[independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/direct-flow-beltrami-audit.json) retain the failure.
The post-failure [pressure trace](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/direct-flow-pressure-diagnostic-plan.md) finds
oscillation consistent with the predicted lattice acoustic period. That is an
exploratory correlation, not proof of cause or a correction; the gate remains
failed. Pressure here is derived from the lattice equation of state and compared
after removal of its mean.

## Initialization follow-up

A [controlled CPU experiment](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/direct-flow-initialization-experiment-plan.md)
compared the original equilibrium initialization with proposed stress,
continuity, and combined corrections on the original cases. The stress term
reduced velocity error but pressure remained nonmonotone. The continuity-only
variant produced monotone pressure errors on those already-observed grids,
while increasing the coarse-grid pressure error; the combined variant remained
nonmonotone. The [results](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/direct-flow-initialization-experiment.json)
and [independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/direct-flow-initialization-audit.json) include
exact control replays, separately calculated derivatives and every sampled frame.
These are exploratory results, not a replacement for the original failed gate.

A [discrete acoustic diagnostic](beltrami-discrete-acoustics.md) predicts the
pressure **difference** between the two archived starts from their actual
initial-population difference, with relative errors of 1.77%, 1.98% and 5.28%
on the three original CPU grids. An independent Fourier and matrix-power audit
reproduced the comparison. This supports a linear-response explanation for
that perturbation, but does not establish the cause of the control's complete
pressure error or resolve the frozen failure.

A [periodic pressure and continuity initializer](periodic-continuity-initializer.md)
passes formulation checks on three synthetic fields. On the previously observed
Taylor–Green grids its finest CPU pressure error falls from 0.936% to 0.624%,
while the middle-grid error rises from 8.19% to 9.21%; the earlier specialized
correction gives similar results. This exploratory result does not fix the
original Beltrami failure or establish general initialization support.

A later [constrained non-equilibrium initializer](constrained-lattice-initializer.md)
preserves the original density and momentum and improves velocity error on all
three observed grids. It still fails the pressure-refinement gate on CPU,
Vulkan and f64, and is not adopted.

A subsequent [density-relaxed initializer](density-relaxed-initializer.md)
passes the exploratory checks on the observed Beltrami grids and a separately
planned new mixed periodic field. On the holdout it reduces fine-grid velocity
and pressure errors versus the equilibrium control, which also passes. The
initialization is CPU-expensive, does not improve the original fine-grid
pressure error, and is not general 3D acceptance or an adopted solver change.

The later [adaptive stopping study](adaptive-lattice-initializer.md) matches
the fixed periodic results within its declared tolerances while reducing the
measured 48³ CPU initialization time. It does not alter the original failure
or establish general boundary or clinical validity.

In a later [mixed three-dimensional periodic test](mixed-flow-benchmark.md),
the uncorrected start passes the fixed comparison checks against a converged
incompressible reference. The corrected start fails the pressure timestep
sensitivity trend on both CPU and Vulkan, despite lower fine-grid pressure
error. This is a failed correction gate, not general 3D acceptance.

The [follow-up plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/direct-flow-continuity-holdout-plan.md) fixed new grid
sizes, amplitude, duration and checks before execution. Both the uncorrected
control and continuity candidate passed on CPU and Vulkan. CPU gauge-free
pressure errors at N=12,24,48 were 7.899%, 2.267%, 0.882% for the control
and 4.320%, 1.661%, 0.843% for the candidate. Vulkan results were comparable.
Because the control also passed, this does not establish that the candidate
solves the original failure. The correction is confined to the benchmark
example, not the solver's general initializer.

Pressure remained sensitive to changing the fixed-grid timestep and relaxation:
the candidate's N=24 CPU pressure differences, normalized by the reference
pressure norm, were 1.44% from nominal to 2x steps and 5.74% from 2x to 4x.
The plan's time-sensitivity gate applied to velocity; pressure differences were
reported separately and were not gated. The corresponding CPU/Vulkan pressure
difference at 4x steps was 7.58% relative to the CPU pressure norm, also reported
rather than gated. This warrants further pressure and precision investigation.
The [full results](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/direct-flow-continuity-holdout.json) and
[independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/direct-flow-continuity-holdout-audit.json) retain
all 20 runs and the declared gates. Existing [channel/shear](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/direct-flow-after-continuity-channel-replay.json)
and [failed Beltrami](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/direct-flow-after-continuity-beltrami-replay.json)
arrays replayed bit for bit with the new example executable.

For the N=48 candidate, one CPU run took 4.89 s and one Vulkan run took 0.38 s
end to end; the GPU timestamp was 0.14 s. Peak process RSS was about 40 MiB
and 73 MiB respectively, and the GPU allocated about 24 MiB in explicit
buffers. Sampled device-wide VRAM included other workloads. These are individual
measurements for this synthetic case and do not establish a general speedup.

## Pressure precision investigation

A [saved-state diagnostic](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/direct-flow-pressure-roundoff-plan.md) reconstructed
pressure from the same f32 populations using both the original f32 summation
and f64 summation. For the N=24 continuity case, the 2x-to-4x timestep pressure
difference changed from 5.74% to 5.59% of the analytical pressure norm. Thus
most of that discrepancy is already present in the evolved populations, rather
than arising solely when the final density is summed. The
[results](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/direct-flow-pressure-roundoff.json) cover 30 saved CPU/GPU
runs and were [independently checked](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/direct-flow-pressure-roundoff-audit.json).

A separate [f64 CPU evolution](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/direct-flow-f64-evolution-plan.md) started from
the exact same saved f32 populations and used the same f32-rounded relaxation
coefficient. For that case its 2x-to-4x pressure difference was 0.62% using
f32-rounded weights. This is evidence that evolution precision matters in these
cases; it does not separate every initialization and discretization effect.
Both f64 weight modes passed a full independent one-step comparison and a
[separate final-state audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/direct-flow-f64-evolution-audit.json).
At 656 steps the relative mass drift was about 1.86e-5 with f32-rounded weights
and 7.2e-14 with exact f64 rational weights. The f64 reference is a CPU
discrete-lattice comparison, not an independent continuum or GPU solver.

A [centered-population f32 CPU prototype](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/direct-flow-shifted-population-plan.md)
stores each population relative to its fixed lattice weight. On nine previously
observed cases, all predeclared comparison gates passed: the largest pressure
difference from the f64 rounded-weight reference was 0.0125% of the analytical
pressure norm, below the fixed 1% target. Its rounded-weight mass drift remains
present. The [results](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/direct-flow-shifted-precision.json) and
[independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/direct-flow-shifted-precision-audit.json) preserve
the numerical evidence. Source portability edits were followed by bit-for-bit
replays of the [f64](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/direct-flow-f64-evolution-replay.json) and
[centered f32](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/direct-flow-shifted-precision-replay.json) outputs.
This candidate is not the production solver; it still needs independent-case
and general-boundary validation. The original nonlinear pressure gate
remains failed.

## Centered Vulkan and adjusted-initialization follow-up

The [centered Vulkan plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/direct-flow-centered-vulkan-plan.md) compared the
centered CPU and hardware Vulkan implementations with the f64 CPU reference on
15 saved periodic cases. All declared precision, parity and resource checks
passed. The largest centered pressure difference from f64 was 0.0125% of the
analytical pressure norm; the largest CPU/Vulkan pressure difference was 0.0152%.
The [results](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/direct-flow-centered-vulkan.json) and
[independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/direct-flow-centered-vulkan-audit.json) include
all 45 runs. The GPU was an AMD Radeon RX 6600 XT using Vulkan RADV. For one
N=48 continuity case, CPU and GPU process wall times were 3.20 s and 0.24 s;
the GPU timestamp was 0.071 s. These are individual synthetic-case measurements,
not a general speedup or real-time claim. The experimental GPU runner also
[rejected malformed and oversized inputs](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/direct-flow-centered-vulkan-guards.json)
without writing numerical results.

The original equilibrium-initialized pressure errors remained nonmonotone on
all three implementations, including f64. In a separate
[follow-up](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/direct-flow-centered-continuity-original-plan.md), the continuity
adjustment was applied to the initial populations. With those **altered initial
states**, CPU pressure errors at N=8,16,32 were 8.011%, 3.209%, 0.753% and
the specified refinement, fine-grid and velocity time-sensitivity checks passed
on CPU, Vulkan and f64. The [results](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/direct-flow-centered-continuity.json)
and [independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/direct-flow-centered-continuity-audit.json)
record all 15 runs and check the initial perturbation. The maximum prescribed
initial velocity change was 1.33e-5 m/s. These were already-observed cases;
the adjusted-state result does not change the original frozen failure or
establish independent physical validation.

The ordinary solver's original [channel/shear](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/direct-flow-centered-channel-replay.json)
and [Beltrami](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/direct-flow-centered-beltrami-replay.json) outputs
again matched their frozen arrays bit for bit. Centered execution remains in
separate research examples and has no general coupled-solver support.

## Centered forced channel

The [forced-channel plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/direct-flow-centered-forced-channel-plan.md) extends
the centered research examples with uniform Guo forcing and stationary halfway
bounce-back walls. On the five saved channel configurations, centered CPU,
hardware Vulkan and the f64 CPU reference all passed the declared precision,
parity, resource, analytical refinement and time-sensitivity checks. At N=32,
velocity relative L2 errors were 0.1039% on CPU and 0.1040% on Vulkan; flow
errors were 0.0056% and 0.0059%, respectively. The largest CPU/Vulkan velocity
difference across the five cases was 0.000435% of the analytical velocity norm.

The independent [audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/direct-flow-centered-forced-channel-audit.json)
checks the saved populations, analytical errors and gates, and verifies that
both the wall reflection and force contribute in the nonuniform one-step case.
The [results](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/direct-flow-centered-forced-channel.json) include 15
runs and the measured resources. In one N=32 case, CPU and Vulkan process wall
times were 2.62 s and 0.19 s; the GPU timestamp was 0.10 s. These are individual
synthetic-case observations. The channel uses an imposed body force, not a
resolved inlet or outlet pressure boundary.

The [first preflight](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/direct-flow-centered-channel-first-preflight.json)
found that adding the wall and force branches changed the existing periodic GPU
output at the bit level, so the campaign stopped. Preserving the earlier periodic
shader separately restored [bit-for-bit periodic replay](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/direct-flow-centered-channel-preflight.json)
before the channel runs. The current GPU runner also
[rejects malformed inputs](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/direct-flow-centered-channel-guards.json).
The centered method remains a research implementation; curved anatomy, general
pressure boundaries, moving walls, coupling and clinical validation remain
unverified. The original Beltrami benchmark remains failed.

## Voxelized circular tube

The [circular-tube plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/direct-flow-circular-tube-plan.md) extends the
centered CPU, Vulkan and f64 research examples to a rigid circular cross-section
represented by fluid and solid lattice cells. Halfway bounce-back reflects
fluid-solid links; the streamwise direction is periodic and flow is driven by
a uniform body force. This is an approximate voxel wall, not a conforming
anatomical surface or a solved inlet/outlet pressure boundary.

All fixed precision, parity and analytical checks passed. On Vulkan, velocity
relative L2 errors at N=12,24,48 were 14.44%, 7.55%, 3.77%; total-flow errors
were 15.85%, 7.20%, 3.61%. The fine-grid limits were 10%, and both errors
decreased under the declared joint space/time refinement. The voxelized
cross-sectional area differed from the exact circle by 13.18%, 0.97%, and
0.97% at those grids; flow integration used the actual voxel area without
renormalization. CPU and f64 results were comparable.

The [preflight](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/direct-flow-centered-tube-preflight.json) checks a
nonuniform one-step reflection and forcing update against independent f64
arithmetic, and replays the earlier planar and periodic outputs bit for bit.
The [independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/direct-flow-centered-tube-audit.json)
reconstructs fluid-only mass and fields, checks fluid-solid links, and compares
the analytical reference with a separate radial finite-volume calculation.
The [full results](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/direct-flow-centered-tube.json) retain all nine
runs and measured resources. For one N=48 case, CPU and Vulkan process wall
times were 1.63 s and 0.24 s, with a 0.077 s GPU timestamp; these are single
synthetic-case observations. The GPU input [guards](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/direct-flow-centered-tube-guards.json)
were also checked.

This result validates the stated idealized circular-tube case only. General
anatomical boundaries, resolved inlet/outlet conditions, moving walls, coupling
and clinical validation remain open. The original Beltrami benchmark remains
failed.

The [reusable voxel adapter](voxel-flow-adapter.md) now accepts an explicit
three-dimensional fluid/solid mask and provides CPU/Vulkan trials with explicit
commit and cancellation. It reproduces these frozen tube results and has an
independently checked nonuniform-mask one-step test. Its scope and validation
limits remain those of the stated research cases. A distinct two-dimensional
Taylor–Green vortex repeated in three dimensions also passes its fixed pressure
and velocity checks; see the [adapter evidence](voxel-flow-adapter.md).

## Verification and next steps

A separate [aligned pressure-plane CPU experiment](direct-flow-pressure-boundary.md)
now tests an actual inlet and outlet on a synthetic planar channel. Its fixed
refinement, pressure, flow and storage-aware mass checks passed. It remains an
isolated example without general boundary validation or coupling. A later
[hardware Vulkan parity run](direct-flow-pressure-boundary-vulkan.md) passed its
fixed checks on the same cases; the original Beltrami failure is unchanged.
A separately planned [pulsatile pressure-plane test](direct-flow-pulsatile-pressure.md)
also passes CPU/Vulkan refinement and flow-reversal checks on the aligned
channel, with substantial coarse-grid error and no anatomical coupling claim.

The [build record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/direct-flow-build-checks.json) records 15 successful
commands: formatting, CPU and GPU tests and Clippy on Rust 1.88 and 1.99,
explicit GPU hardware tests on both, a workspace check, and release builds.
The [CPU-only check](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/direct-flow-cpu-only-checks.json) verifies that
the default CPU build has no GPU runtime dependency and rejects an explicit
Vulkan request. Independent replay checks show the current build reproduces
the earlier [channel/shear](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/direct-flow-channel-replay.json) and
[Beltrami](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/direct-flow-beltrami-replay.json) numerical arrays bit for
bit, including the failed gate. The drivers now return a failing exit status
when declared gates fail; the earlier result and exit behavior are preserved.

The immediate scientific task is to investigate pressure convergence and pass
the frozen nonlinear benchmark under a justified, independently validated
initialization, then broaden boundary, geometry and reference
validation before coupling to the existing 0D/1D circulation. Rich failed-state
diagnostics, atomic multiphysics coordination, energy exchange and moving-wall
validation are also missing. Earlier full numerical records, source snapshots,
logs and executables are in the private direct-flow checkpoint release; the
subsequent initialization and precision experiments are currently local.

A later [velocity-derived pressure diagnostic](beltrami-velocity-pressure-diagnostic.md)
reanalyses the frozen periodic Beltrami fields using a projected incompressible
Poisson pressure. It reveals different spatial and timestep sensitivities, but
the derived pressure is worse in some cases and the original gate remains failed.
