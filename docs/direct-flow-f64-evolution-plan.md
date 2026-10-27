# Double-precision discrete evolution diagnostic

Fix this plan after the pressure-reconstruction diagnostic and before running
the comparison. The earlier f64 reconstruction leaves most of the observed
pressure sensitivity in the saved f32 populations. That observation alone
does not identify whether time-stepping roundoff, the numerical scheme, or
initial conditions dominate.

Implement a separate CPU-only f64 D3Q19 stream-then-BGK-collide reference for
unforced, periodic grids. Start each run from the exact archived f32 population
array widened to f64, preserving the original state and settings; use the same
f32-rounded relaxation coefficient as the production kernel. Compare two
predeclared quadrature representations: the f32-rounded lattice weights widened
to f64, and exact f64 rational weights. The former isolates arithmetic precision
more closely; the latter also tests the effect of the rounded weights. Neither
is an exact incompressible Navier–Stokes reference.

Run nominal, 2x and 4x step counts for the original N=16 Beltrami case and for
both N=24 holdout variants. Each run uses the same f32 initial array as the
corresponding CPU and Vulkan benchmark; all use 4 CPU threads and report setup,
elapsed time, peak process memory, population and field hashes, finite-state
checks, and mass drift. Record full f64 final populations. Cap each run at
120 seconds, CPU process peak RSS at 2 GiB, whole campaign at 1800 seconds and
output at 1 GiB. Record every failure instead of replacing it.

Before interpreting the final results, independently compute a full one-step
f64 result using vectorized array operations and check all population entries
against the reference executable for both weight modes. Check source and binary
hashes and reconstruct the final f64 moments independently. Compare analytical
gauge-free pressure/velocity errors, fixed-grid pressure differences, and
f64-versus-original-f32 results. If f64 evolution materially reduces the
difference, that is evidence that precision or the weight representation
matters in these cases; it does not isolate a unique underlying cause or certify
general 3D flow. Original failed gates remain unchanged. No GPU f64 or clinical
acceptance is claimed.
