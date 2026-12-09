# Periodic pressure and continuity initialization

An experimental Fourier formulation computes the initial incompressible
pressure and its time derivative from a smooth divergence-free velocity field,
then solves a periodic Poisson equation for a small velocity correction that
enforces leading-order continuum continuity. The equations, assumptions, fixed
test fields and thresholds are in the [formulation plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/periodic-continuity-initializer-plan.md).
This is research code for periodic fields, not a general or boundary-aware
solver initializer.

The formulation passed its checks on Beltrami, Taylor–Green, and a mixed
three-dimensional periodic field at N=16 and 32. Analytical pressure and its
derivative agreed on the first two fields, and a centered velocity perturbation
reproduced the pressure derivative on all three. The greatest normalized
continuity residual using the exact planned denominator was 2.21e-11. The
original results use the sum of the two separate term norms as denominator; the
[follow-up audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/periodic-continuity-formulation-audit.json) checks
the slightly stricter denominator specified in the plan. The full
[formulation results](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/periodic-continuity-formulation.json) record
each check. These are algebraic and synthetic checks, not CFD validation.

A separately [planned solver experiment](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/periodic-continuity-solver-plan.md)
applied the correction to archived Taylor–Green equilibrium populations.
The same inputs were run through the centered voxel CPU, hardware Vulkan and
f64 research paths. Its declared physics, resource, parity and fine-grid
improvement checks passed. CPU pressure relative L2 errors were:

| Grid | Equilibrium start | New periodic correction | Earlier specialized correction |
| --- | ---: | ---: | ---: |
| 8³ | 22.12% | 20.96% | 20.96% |
| 16³ | 8.19% | 9.21% | 9.21% |
| 32³ | 0.936% | 0.624% | 0.626% |

The correction reduced the error at the coarse and fine grids but increased it
at the middle grid. Its Taylor–Green results closely match the previously
tested specialized correction, rather than demonstrating a distinctly better
method. These grids and their baseline results were already observed. The
[solver results](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/periodic-continuity-solver.json) retain all backend
measurements and the [audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/periodic-continuity-solver-audit.json)
reconstructs the initial populations from the analytical Taylor–Green pressure
and derivative, verifies saved hashes, and independently recomputes errors and
population positivity. The audit does not supply an independent CFD reference.
The GPU was an AMD Radeon RX 6600 XT using RADV; the nine solver runs completed
within the declared resource limits.

The first campaign attempt stopped before any solver run because the harness
tried to copy an absolute source path onto itself. The path handling was fixed
and the successful campaign was saved separately as version 2.

The method changes the prescribed velocity and neglects non-equilibrium stress,
discrete streaming effects, nonperiodic boundaries, forcing and moving geometry.
The [subsequent mixed-field benchmark](mixed-flow-benchmark.md) compared it with
a converged independent incompressible reference: the corrected start failed
the fixed pressure time-sensitivity trend on CPU and Vulkan, while the control
passed. No initializer has been adopted into the general solver. The original
Beltrami pressure-refinement failure remains failed. Before broader use, test
new initial fields and temporal behavior against an independently verified
reference, including spatial and time refinement and supported boundary cases.
