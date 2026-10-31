# Time-discrete objective mortar transfer

`ObjectiveMortar::newmark_step` constructs an endpoint transfer for a Newmark
step. Starting from the prior structural displacement and velocity, it derives
the endpoint structural velocity and the fluid wall velocity implied by the
nonlinear interface displacement increment. The instantaneous endpoint tangent
usually maps those two velocities differently.

When the mismatch exceeds the supplied L2 tolerance, the step adds a rank-one
correction to the endpoint tangent. Its structural direction is the endpoint
velocity with the best-fit current rigid translation and rotation removed.
The correction matches the discrete wall velocity while leaving rigid velocity
modes unchanged. Its transpose transfers force, preserving virtual work and,
up to the admitted numerical rigid-mode leakage, resultant force and moment at
the endpoint geometry. The caller supplies conditioning, leakage, gain,
velocity and work limits. A near-rigid step whose secant mismatch cannot be
reconciled under those limits is rejected. If the mismatch is already within
tolerance, the instantaneous tangent is retained.

`continue_newmark_step` carries the previous discrete wall velocity rather than
replacing it with the instantaneous tangent velocity. The variant accepting an
actual structural state checks it against the previous fixed-point guess using
explicit displacement and velocity tolerances. Step construction reserves a
conservative work bound; transfer calls charge their extra interface-node
visits. Construction and vector operations outside those counts retain the
underlying mortar exclusions.

`newmark_work_bound` exposes the conservative per-step reservation, and
`objective_mortar_work_bound` exposes the trial-level mortar reservation for a
chosen iteration and step-work limit.

`tetra_p2_fsi::trial_objective` uses this transfer in an experimental
backward-Euler FSI trial. The first call uses the instantaneous old-state
operator; continuation supplies the prior returned interface step. It checks
the prior force against the prior operator, the old fluid interface geometry,
wall velocities, the interface gap and normals, work budgets, and the existing
coupled power and volume ledgers. Midpoint time stepping is rejected. The
result retains both the physical trial and the interface history required for
the next trial. A separate [pressure-matched circulation trial](objective-circulation.md)
and circulation runs retain that history across coupled steps. The objective
run checkpoint stores the inputs required to reconstruct the accepted transfer. The three-anchor objective frame remains
nonlocal with corrective forces concentrated at its anchors.

Synthetic tests cover a two-step nonlinear transfer and two Stokes FSI trials,
including invalid history, unsupported midpoint, old geometry, cancellation,
and work limits. An independent finite-difference reconstruction checks the
transfer and fluid momentum. The [validation record](../../validation/objective-step-v1/run.json)
retains the inputs, source snapshots and audits. This evidence does not
establish full-cycle, anatomical, or clinical validity.

A separate synthetic 10 ms comparison used 1, 2, 4 and 8 steps. Adjacent
nodal velocity L2 differences were approximately 2.83e-5, 1.42e-5 and
7.12e-6 m/s; pressure differences were 6.64e-4, 2.04e-5 and 1.49e-5 Pa.
Structural-displacement differences were 1.84e-8, 2.30e-8 and 1.50e-8 m,
so they are not monotonic. These are differences between numerical solutions,
not exact errors; coupled temporal and spatial convergence remains open.
