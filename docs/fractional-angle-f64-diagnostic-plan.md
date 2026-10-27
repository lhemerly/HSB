# N=16 fractional-pressure f64 diagnostic

The fixed-grid angle study found growing velocity and pressure sensitivity as
the timestep shrank. Test whether f32 arithmetic alone explains that observed
N=16 behavior by evolving the exact saved 1x, 2x and 4x CPU initial shifted
populations and compact topology independently in f64. Preserve each original
physical configuration, cap schedule, effective fractional intersections,
legacy collision and step count. Widen the archived f32 lattice weights,
relaxation coefficient, target density and fractions to f64; do not fit or
reinitialize the states. The f64 implementation uses the same mathematical
update but different arithmetic and operation order, so it is a precision
isolation, not an independent continuum solver or a pure timestep order test.

Save the first, pre-final and final f64 populations and every step's signed
per-port transfer and collision change. Independently recompute a first f64
step with a differently ordered component-wise implementation, reconstruct the
final-step transfer and storage ledger, reconstruct final physical fields and
verify the exact source run, audit, seed, mask, node and fraction hashes.
Require the f64 mass ledger residual <=1e-10 of initial interior mass and
first-step population agreement <=2e-15. Compare each f64 result with its
frozen f32 CPU result on the same central original-fluid cells: demand the
velocity-field difference <=1% of the analytical velocity norm and both raw
and mean-free pressure-field differences <=1% of the analytical pressure norm.
Report f64 and f32 reference errors and 1x-to-2x and 2x-to-4x changes, without
altering any previous physics gates. If f64 and f32 are close but sensitivity
persists, f32 evolution alone is unlikely to explain it; if they differ beyond
the limits, the causes remain open. Do not extrapolate an N=16 result to N=32.

Use <=180 s, <=2 GiB RSS and <=6 GiB address space per process, <=100 MiB/file,
<=1 GiB output and <=1800 s campaign, single-threaded numerical libraries.
Preserve source, input, output hashes, resource observations and failures. No
anatomical or clinical simulation, no modification of saved f32 runs, and no
retroactive change to the failed angle or timestep gates.
