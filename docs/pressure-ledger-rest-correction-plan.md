# Matched rest-population collision correction experiment

The ledger diagnostic found substantial cumulative collision contributions in
the fixed shifted N=16 pressure cases. Test the already implemented opt-in
`RestMassCorrection` on the same archived initial populations, geometry,
fractions, pressure schedule and timesteps. Run the aligned and oblique
cases at 1x, 2x and 4x, on CPU and hardware Vulkan. The only intended solver
change is collision mode. These previously observed cases are a diagnostic,
not a holdout; retain all earlier failed benchmarks.

Before running, require all 12 corrected runs to have net absolute cumulative
collision mass <=10% of the matched legacy run, the existing <=1e-8 relative
mass-ledger residual and <=0.15 Mach limit. Retain the earlier CPU/Vulkan
population <=2e-7, velocity <=1e-4 m/s, pressure <=0.001 Pa and per-step
ledger <=1e-11 kg parity limits. Independently reconstruct the geometry and
first corrected collision/ghost step, selected ledger, final fields and
analytic Poiseuille measures; verify baseline and output hashes.

For both geometries and backends, require the original sensitivity gate:
each successive central-velocity difference <=2% of analytic velocity norm
and the second <= the first. For each case report absolute analytical
velocity, pressure and port-flow errors against the frozen references. As an
additional prospective diagnostic require 4x central-pressure error to be at
most 80% of its matched legacy error. A failed gate remains failed and must be
reported, even if collision drift falls. These thresholds are exploratory;
BGK relaxation changes with timestep, and the reference is a finite-time
continuum comparison with unmodeled end and wall differences.

Preserve all run/audit results, source and input hashes, exact binary and
resource records. Use <=180 s and 2 GiB RSS per process, <=128 MiB explicit
GPU buffers, >=1 GiB VRAM headroom, <=100 MiB/file, <=1 GiB output and
<=1800 s campaign. No clinical or anatomical validation follows.
