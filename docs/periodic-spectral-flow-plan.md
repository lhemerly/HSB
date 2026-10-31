# Periodic incompressible reference flow: fixed implementation and checks

Implement a CPU f64, three-dimensional, periodic, constant-density
incompressible Navier–Stokes solver as an independent research reference. Use
a Fourier Galerkin projection with the strict componentwise two-thirds rule,
the rotational nonlinear term, and a fourth-order integrating-factor
Runge–Kutta step for exact viscous linear evolution. Recover mean-free
incompressible pressure using the existing separate spectral Poisson routine.
Reject non-divergence-free or non-band-limited inputs rather than silently
altering them, limit size and each step's advective CFL, and commit only after
all stages succeed. Validate cancellation, invalid inputs and atomic rollback.

Before examining results, require smooth periodic shear and zero-drift
Beltrami analytical velocity and pressure errors below 1e-9 at 8³, 16³ and
32³ (the Beltrami case reaches 0.05 s as in the frozen lattice experiment),
and a translated unequal-amplitude Beltrami field at 12³ and 24³ to
converge at fourth order in time under successive halvings, with fine errors
below 1e-7. Include a genuinely nonlinear Taylor–Green flow against an
independently implemented numerical reference and check short-time temporal
refinement, mean momentum, divergence and viscous energy behavior. Fix any
failed gates transparently; do not change thresholds after observing results.
For the independent Taylor–Green check, use the 12³ cell-centered box,
amplitude 0.02 m/s and 0.032 s duration defined in the fixture. Compare 16,
32 and 64 solver steps to a separately coded conservative-flux Fourier RK4
reference using 256 and 512 steps. Require the 256/512 reference velocity
difference below 1e-10 of initial velocity norm; consecutive solver error
ratios above 8; the 64-step velocity and pressure errors below 1e-8 of their
reference norms; conserved mean components within 1e-12 m/s; normalized
spectral divergence below 1e-10; and final energy below initial energy.
Run the separate analytical shear fixture at 12³ and 24³ with 32 and 64 steps,
respectively, requiring velocity error below 1e-9 and absolute pressure below
1e-10 Pa. Pressure comparisons use the independently reconstructed mean-free
incompressible Poisson pressure. The saved arrays and executable must be
hashed and each process checked for completion.
Use single CPU processes with 120 s per run, at most 2 GiB RSS and 256 MiB of
retained output. This is a separate incompressible periodic model, not a fix or
replacement of the frozen lattice Beltrami result; it supplies neither walls
nor pressure ports, coupling, GPU acceleration, anatomical or clinical validity.
