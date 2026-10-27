# Aligned pressure-end fixed-grid control

Compare the failed shifted-angle pressure-channel timestep sensitivity with a
new aligned pressure-ended channel using the same N=16, length 4H, width H,
coordinate shifts (+0.17h,-0.23h), periodic span, viscosity, density, cap
pressures, duration and 363/726/1452 steps. Keep the same capped fractional
pressure constructor, candidate-link classification, initialization, CPU and
Vulkan implementations. Rotating the geometry changes its sampled mask, wall
and cap topology and exact interpolation fractions, so this is not an exact
one-variable attribution. The aligned geometry is a new control, and the
previous oblique failures remain frozen.

Before observation require each backend's 1x-to-2x and 2x-to-4x central-region
velocity L2 changes <=2% of the analytic Poiseuille velocity norm and the
second no larger than the first. At each step count require velocity error
<=5%, pressure error <=10%, each port-flow error <=10%, transverse velocity
<=1% of the analytic velocity norm, storage-aware relative mass residual
<=1e-8 and Mach <=0.15. Require the original CPU/Vulkan population, velocity,
pressure and per-step ledger parity gates. Report mean-free pressure changes,
true/effective fractions and clamp counts without new physical thresholds.
Time-step changes also change BGK relaxation, so this is a sensitivity test,
not a pure temporal-order result. Any failed gate is retained.

Independently reconstruct all geometry, candidate admission and chosen links,
fractions, mask, topology, initial seed, fractional f64 first step, second-step
ledger, final fields, analytic reference and gate outcomes. Verify the frozen
oblique pressure and periodic-wall run/audit hashes, preserve all output and
source hashes and resource observations. Use <=180 s and 2 GiB RSS per process,
<=128 MiB explicit GPU buffers, >=1 GiB VRAM headroom, <=100 MiB/file, <=1 GiB
output and <=1800 s campaign. No patient, anatomical pressure or clinical
simulation follows.
