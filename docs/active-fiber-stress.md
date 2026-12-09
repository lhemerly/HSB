# Prescribed active fiber stress

The experimental finite-strain solid can assemble a prescribed per-tetrahedron
fiber stress and solve static equilibrium. For unit reference fiber `f0`,
deformation gradient `F` and nonnegative prescribed coefficient `T` in Pa,
the first Piola stress is `P_active = T (F f0) ⊗ f0`. This follows the
[active-stress form](https://www.sphinxsys.org/html/theory.html) documented by
SPHinXsys. Here `T` is a second-Piola coefficient; the corresponding Cauchy
stress depends on stretch and volume change. It is not assumed to be measured
Cauchy tension. Each tetrahedron has its own fixed fiber and coefficient;
the caller provides both.

The Newton solve includes the exact fixed-`T` tangent
`dP_active[H] = T (H f0) ⊗ f0`. It keeps the existing positive-curvature
requirement and reserves extra cell applications for validation and active
assembly. Invalid fiber lengths, non-unit directions, negative or non-finite
coefficients, work overrun, cancellation and inverted geometry are rejected.
Returned stresses and internal forces combine passive and active terms, but
the returned strain energy and cell energy densities remain **passive only**.
The static solve does not accumulate active work; combined stress is therefore
not the gradient of the returned energy. Changing activation during a solve
is not supported. The separate [dynamic active state](active-fiber-dynamics.md)
accounts for approximate endpoint active work across steps.

Tests check the analytical force on a tetrahedron, objectivity under rotation,
a finite-difference tangent, distinct cellwise fiber directions, total force
balance, zero-tension parity, and contraction against the analytical uniaxial
equilibrium equation. They also cover input, work-budget and cancellation
rejection. These are synthetic static checks, not biological calibration or
an anatomical heart model.

An active full-cycle circulation run, checkpoint binding of fibers and activation, fiber generation,
electrophysiology and clinical validation remain open. The existing
[synthetic activated-cycle run](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/hyperelastic-active-cycle-plan.md) still uses
a passive 3D wall.
