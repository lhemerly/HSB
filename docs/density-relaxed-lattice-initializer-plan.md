# Density-relaxed lattice initialization on observed Beltrami cases

Fix this exploratory plan before implementing and running it. The preceding
moment-constrained candidate improved velocity but failed pressure refinement.
This variant holds the original lattice velocity while allowing local density
and kinetic moments to relax. It is motivated by the iterative pressure and
population initialization described by [Mei et al.](https://www.sciencedirect.com/science/article/pii/S0045793005001477),
but the exact projection and stopping rule below are a separate implementation
and need their own validation.

Use the five original saved equilibrium seeds: N=8,16,32 with 23,91,363
steps and N=16 with 182 and 364 steps. For each seed, compute target lattice
velocity `u0=j0/rho0` and mean density from its actual f32 populations. Widen
the seed to f64. For exactly `2*N*N` iterations, run periodic stream followed
by nonlinear BGK collision with f32-rounded weights and relaxation rate widened
to f64. Compute the global mean-density discrepancy from the original seed;
set each target density to its post-collision value plus that same discrepancy.
Restore velocity using the exact rational D3Q19 projection
`w_i*(delta_rho + 3*c_i dot delta_j)`, where `delta_j` is the difference
between target-density times `u0` and the post-collision momentum. The uniform
mean correction prevents f32-rounded quadrature mass drift during this research
initialization; it does not fix local density. Round once to f32 at the end.

For each case, retain a separately runnable one-iteration result and compare
it to an independent real-space stream/collision/projection calculation with
maximum f64 population difference <=1e-12. For the full initializer require
finite positive populations, maximum velocity error before rounding <=1e-12
lattice units, maximum velocity error after rounding <=2e-7, relative mean-mass
error before rounding <=1e-12, and half-to-full-iteration L2 difference <=0.005
of the full change from the original seed. A denominator below 1e-15 makes the
convergence check indeterminate. Report the pressure/density changes rather
than presuming they are correct. If a case fails preflight, retain its output
and do not run its solver trials.

Evolve accepted seeds with the same archived periodic voxel CPU and hardware
Vulkan paths and the independent f64 reference, on exactly the five cases.
Evaluate the unchanged fine-grid, refinement, mass, Mach, divergence, velocity
timestep-sensitivity and CPU/Vulkan parity criteria from the
[original Beltrami plan](direct-flow-beltrami-plan.md). Report pressure
timestep sensitivity separately. The original cases are already observed;
any candidate pass remains exploratory and does not erase the frozen failure.
No candidate is adopted without an independently fixed new-case study.

Preserve executable and source hashes, initial and final arrays, errors,
resource measurements and all failed attempts. Bound each initializer or
solver process to 120 s and 2 GiB RSS, GPU explicit buffers to 128 MiB with
1 GiB device headroom, campaign time to 1800 s and output to 1 GiB. Use only
synthetic local data; no upload or publication is authorized.
