# Prescribed active-fiber fluid–structure step

The experimental `trial_active_hyperelastic_step` connects the active
finite-strain dynamic state to the existing P2 ALE fluid/solid fixed-point
iteration through a `SurfaceMotion` interface. The caller provides endpoint
tension for each solid cell. Every tentative solid solve starts from the same
old state with the same endpoint tension, and failed trials leave it unchanged.
The returned step binds a fluid model on its owned endpoint mesh and exposes
its active solid state for a subsequent step. This API currently admits
backward-Euler fluid integration; it does not support active mortar/objective
transfer, restart, or a general active equilibrium initializer. A separate
[matching-interface circulation trial](active-fiber-circulation.md) can use it.

The structural work reservation includes the active solve and force
reassembly. The solid energy acceptance includes active work. The coupled
energy ledger reports `active_solid_work_j` and subtracts it from its balance
residual; passive paths retain a missing value and remain readable from older
serialized diagnostics. Active work is the endpoint trapezoidal approximation
described in [active dynamics](active-fiber-dynamics.md), not an exact
continuous-time integral.

A synthetic two-step test starts with an unloaded, stationary fluid and solid,
activates the wall, then releases its prescribed tension. It checks zero
activation against the passive FSI path, nonzero wall motion, active work,
energy acceptance, endpoint model binding, continuation, invalid inputs,
work-budget rejection and cancellation. The first active work was
`6.10e-8 J`; the second was `1.83e-7 J`. An [independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/active-fsi-solid-audit.json)
reassembled the finite-strain and active solid forces, lumped mass, Newmark
kinematics and active work from the [saved trace](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/active-fsi-solid-trace.json).
The largest free solid-balance residual was `5.54e-14 N`. The
[guard tests](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/active-fsi-solid-audit-guards.txt) rejected altered
force, displacement, tension, mass and work.

The independent audit is limited to solid balance and work. It does not
independently validate fluid or interface equations, spatial or temporal
refinement, a full cardiac cycle, physiological activation, anatomical
geometry or clinical accuracy. The earlier
[32-step cycle](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/hyperelastic-active-cycle-plan.md) remains a passive-wall run.
