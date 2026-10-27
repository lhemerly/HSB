# Pressure reconstruction precision diagnostic

Fix this diagnostic before reading its output. It analyzes the already-saved
single-precision final populations; it does not rerun or change the solver,
adjust the initial state, or change any earlier acceptance criterion.

For every Beltrami case in the original benchmark (three grid sizes and two
additional fixed-grid timestep/relaxation settings, CPU and Vulkan) and the
subsequent holdout (control and continuity variants, three grid sizes and two
additional timestep/relaxation settings, CPU and Vulkan), compare:

1. The archived density and pressure fields produced by sequential f32 moment
   accumulation and reported as f64 in SI units.
2. Density accumulated in f64 directly from the exact archived f32 populations,
   then converted to SI and to gauge-free equation-of-state pressure.

Verify all archived population, density and report hashes against their run
records and check the existing f32 density reconstruction. At three fixed
positions per run independently cross-check the f64 sum with `math.fsum`.
Use the original exact analytical pressure, density, grid and timestep for each
case. Report analytical pressure error, reconstruction disagreement, pressure
projection and orthogonal residual. Compare CPU/Vulkan pressure and the two
fixed-grid timestep differences in both reconstruction methods.

This separates *output summation* from the error already embedded in the f32
populations. A smaller f64 reconstruction error alone cannot prove which part
of the time sensitivity is due to initialization, lattice compressibility,
discretization, or rounding during time stepping. Record all outcomes and
source hashes, with no patient data, upload, publication, or acceptance claim.
