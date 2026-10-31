# Manufactured dynamic motion on the prepared solid pipe

This fixed check uses the tetrahedralized svMultiPhysics pipe **geometry** with
one source coordinate unit treated as one metre only as a placeholder. It does
not reproduce the upstream FSI case or establish its units.

Use the neo-Hookean/Miehe solid with `E = 1e6 Pa`, Poisson ratio `0.3`,
density `1000 kg/m³`, lumped mass and no constraints. Set `u(0) = 0`,
`v(0) = A X`, `a(0) = 0`, and take one `dt = 0.01 s` Newmark step, with

```text
A = [[0.2, 0.1, 0], [0, -0.15, 0.05], [0, 0, 0.1]].
```

The exact manufactured displacement is `u(t) = t A X`, with constant
velocity and zero acceleration. Supply the exact assembled nodal internal
force for `F(t) = I + t A` as the external endpoint force; initial force is
zero. This is an artificial manufactured load, not a wall pressure or a
fluid-coupled traction. The example assembles the load from the material
stress and reference gradients; a separately frozen NumPy auditor must
independently reconstruct the stress, mass, forces and endpoint equilibrium.

Use Newton-CG absolute free-residual tolerance `1e-6 N`, relative tolerance
`1e-10`, linear relative tolerance `1e-7`, at most 20 Newton iterations,
1,000 linear iterations per step, 20 backtracks and 200,000,000 cell
applications. Commit only if the per-step energy residual is below 1% of the
largest initial or final energy or work, with absolute allowance `1e-6 J`.
The nonlinear Newmark method does not have an exact energy identity; this is
a bounded diagnostic acceptance, not a claim of energy conservation.

Require displacement component error below `1e-8 m`, velocity component error
below `1e-6 m/s`, acceleration component error below `1e-4 m/s²` and free
residual norm below `1e-3 N`. Independently verify nodal mass, force and
equilibrium, plus the saved energy and work. Report all errors, iterations and
energy residual without tuning after the run. This is one manufactured
structural timestep, not patient-specific, clinical or cross-solver validation.
