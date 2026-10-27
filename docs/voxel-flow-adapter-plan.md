# Reusable centered voxel-flow adapter

This plan is fixed before implementation and validation. Previous successful
circular-tube results used benchmark-specific examples; this work makes the
centered D3Q19 update reusable without claiming general anatomical accuracy or
multiphysics coupling.

Implement a separate research adapter accepting a validated Cartesian SI
configuration and an explicit immutable fluid/solid mask. All three outer
directions are periodic; a caller may use solid cells to bound the fluid region.
A pull link from fluid into a solid cell uses stationary halfway bounce-back.
Solid populations stay fixed and are excluded from mass and returned physical
fields. The update uses f32 centered populations, the same uniform x-directed
Guo force and half-force velocity convention as the frozen tube experiment.
The mask may vary in all three axes, but the adapter does not certify topology,
geometry, wall accuracy, inlet/outlet pressure, or a patient-specific model.

Committed state is immutable. Trial execution uses independent buffers;
explicit commit requires the existing Mach and mass-drift limits. Cancellation
or numerical failure returns an error with a completed-step count and, where
available, the failing cell; the committed state stays unchanged. CPU checks
cancellation during each step. GPU uses bounded chunks of at most 64 steps,
checks a diagnostic buffer after each chunk and checks cancellation between
chunks. GPU failures report the last fully accepted chunk rather than a false
exact failure step. Reject invalid shape, invalid physical parameters, an empty
fluid mask, nonfinite state and unsupported `wall_y` shortcut. Explicit import
of centered populations must validate state and a nonnegative step count.

Predeclared numerical checks:

1. Reproduce the three frozen circular-tube inputs and masks. The reusable CPU
   centered arrays should match the frozen specialized CPU arrays bit for bit;
   compare Vulkan against the frozen specialized Vulkan and f64 reference with
   relative velocity L2 <=0.005 of the analytical norm and max component
   difference <=1e-4 m/s. Retain the original tube's analytical velocity/flow
   gates, valid fluid-only mass, resource limits and GPU headroom.
2. Use a separate nonuniform N=8 case with a mask that varies in x, y and z,
   including a three-cell interior obstacle and solid strips at y=0 and z=0.
   Compare every one-step CPU/GPU population against an independent f64
   stream/bounce/force reference (rtol 1e-5, atol 2e-7). Verify that periodic
   wrap and fluid-solid links both contribute, solids are unchanged, and
   CPU/GPU start from the same state.
3. Test malformed masks, unsupported boundary options, nonfinite input,
   step/resource limits, import/restore equivalence, immutable trial state,
   rejection on acceptance limits, CPU cancellation after a completed step,
   GPU cancellation after a submitted chunk, device errors and simultaneous
   GPU-use rejection. GPU tests must use actual hardware, never a software
   fallback. No timeout or failure may be presented as an accepted solve.

Use the original 120 s/run, 2 GiB host RSS, 128 MiB explicitly allocated GPU
buffers, 1 GiB sampled device-wide VRAM headroom, 1800 s campaign and 1 GiB
output budgets. Preserve source snapshots, commands, errors, raw arrays and
the previously failed benchmark. A passing adapter validates only these numerical
cases; pressure convergence, more general boundaries, serialization formats,
port and energy exchange, coupling, anatomy and clinical validation remain
separate work. Use synthetic data only; no upload or publication.
