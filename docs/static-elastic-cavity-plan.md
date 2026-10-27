# Coupled static elastic cavity: fixed benchmark plan

Build a bounded synthetic benchmark from actual existing components: a unit
cube fluid reference mesh, a unit cube linearly elastic solid slab sharing one
planar face, coplanar traction transfer, static tetrahedral elasticity,
prescribed fluid mesh motion and cellwise swept-volume checks. The opposite
solid face is fixed in x; all solid y/z degrees are fixed. Fluid x=0 vertices
stay fixed and x=1 vertices follow the corresponding solid interface nodes.
Check the mapped fluid and solid displacement at every interface quadrature
point. All other fluid boundary faces have zero normal swept volume for this
particular motion.

For a uniform nominal pressure guess, form a zero-velocity pressure field,
transfer its pressure traction, solve the solid, move the fluid mesh and
evaluate `p_target = p0 + B*(1/V - 1)` in SI units (`V0 = 1 m³`). `B` is the
bulk modulus at the reference volume; its tangent value is `B/V` when volume
is expressed numerically in m³. This is a deliberately simple closed,
compressible lumped pressure law, not a 3D fluid
momentum solution or realistic blood compressibility. Iterate the pressure
using a declared relaxation factor until `|p_target-p| <= 1e-8 Pa`; bound the
iteration count and report nonconvergence, cancellation and invalid inputs
without returning an accepted result or mutating the case.

Require every candidate to pass interface displacement compatibility, local
and global geometric-conservation checks, and reference-configuration virtual
work consistency. At acceptance check `fluid interface work = solid load work
= 2*elastic strain energy = p*(V-1)` within `1e-10 J` absolute tolerance.
This is a static work identity, not a dynamic energy budget; no claim is made
about dissipation, fluid kinetic energy, temporal power or physiological FSI.

Before execution, use `E=1e6 Pa`, `ν=0.3`, `p0=100 Pa`, and `B=1e6 Pa`.
Independently compare pressure, displacement and volume against the positive
root of `k*u² + (k+B-p0)*u - p0 = 0`, where
`k = E*(1-ν)/((1+ν)*(1-2ν))` for this constrained slab. Require displacement
and volume agreement `<= 2e-12 m`, and pressure agreement `<= 2e-8 Pa`.
Check both relaxation 0.5 and 1.0, plus zero bulk modulus and zero pressure
controls against the appropriate independent equations. Require bounded
failure for one iteration, cancellation and invalid inputs; verify repeated
solves leave the case geometry unchanged. Run focused tests and strict Clippy
on Rust 1.88 and the installed default toolchain, the existing geometry,
field and coupling regressions, and an independent analytic audit.

This is a synthetic, static fluid-pressure/solid-deformation feedback milestone.
Moving-wall flow, fluid momentum and inertia, actual cardiac mechanics,
time-accurate strong coupling, global self-intersection certification, FSI
stability and clinical validity remain open.
