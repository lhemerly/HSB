# Periodic continuity initialization: Taylor–Green solver experiment

This plan is fixed after the formulation checks and before this solver
experiment. It tests whether the new general periodic continuity correction
improves pressure against the known two-dimensional Taylor–Green solution.
The grids, seed fields and existing equilibrium and specialized continuity
results have already been observed; this experiment is exploratory, not an
independent holdout or a replacement for the failed Beltrami gate.

Use the archived equilibrium seeds and existing voxel CPU, Vulkan and f64
executables from the [Taylor–Green benchmark](voxel-taylor-green-plan.md).
First verify the archived executable and seed hashes against its contract and
results. Use exactly N=8,16,32, corresponding time steps 23,91,363, duration
0.05 s, amplitude 0.004 m/s and its other constants. The proposed correction
is the fixed pressure-Poisson/continuity solution in the
[formulation plan](periodic-continuity-initializer-plan.md), using the analytic
initial velocity, not a pressure-error fit. Add `3*w*r*(dt/h)*c dot delta_u`
to the archived equilibrium populations and round once to f32. All backends
receive the same saved populations. Retain and hash those inputs and outputs.

For each backend, record final velocity and gauge-free pressure errors versus
the analytic solution and report the prior equilibrium and specialized
continuity results beside them. Require finite positive density and populations,
Mach <=0.15, relative mass drift <=0.002, velocity errors decreasing with
refinement and ratios >=1.25, pressure errors decreasing at each grid, finest
velocity error <=0.05 and pressure error <=0.20, and finest normalized discrete
divergence <=0.05. Require CPU/Vulkan velocity difference <=0.005 of analytic
velocity norm and <=1e-4 m/s maximum, and report pressure differences. Require
the finest-grid pressure error to be no greater than the archived equilibrium
result on each backend to classify this exploratory test as improving the
finest pressure. Record both the physics checks and the improvement check,
including failures; do not change these thresholds retrospectively.

Limit each process to 120 s, CPU RSS to 2 GiB, allocated GPU buffers to 128 MiB,
campaign time to 1800 s and output to 1 GiB. Record actual hardware identity,
timings, resource checks, source hashes and initial hashes. Do not infer
independent numerical acceptance, general flow validity, or clinical use from
these already-observed periodic synthetic cases. No external data, upload or
publication is involved.
