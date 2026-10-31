# Five-step converted-pipe FSI sequence

The [one-step converted-pipe run](svmultiphysics-pipe-fsi-warm-80-plan.md#observed-result)
passed its declared solver and independent solid/interface checks. The upstream
reference is at step five; matching its time requires advancing actual fluid
and solid states through five steps, not changing a timestamp. The
[sequence API](hyperelastic-fsi-sequence.md) has passed bounded synthetic
continuity tests.

Add a separate probe mode that writes one immutable trace for each accepted
step and a completion manifest only after all five finish. Preserve the
one-step physics, tolerances, per-step and aggregate work admissions, and
80-iteration maximum; use constant numerical loads. Include the true prior
solid displacement, velocity, acceleration and force, plus old and endpoint
fluid velocity, pressure, momentum residual and mesh coordinates, in each step
trace, and
record tentative coupling and solid trials. On any failure retain the partial
traces and report that the sequence is incomplete.

Extend the independent auditor for a later trace only when its previous trace
is supplied: check step number and time, matching reference mesh and material,
and exact prior solid- and fluid-state continuity, then reassemble Newmark kinematics,
solid equilibrium and interface force transfer. Preserve the existing
single-step auditor behavior and verify the accepted first-step artifact again.
Synthetic sequence/mutation tests must check rejection of missing or altered
prior state and wrong time. A completed five-step Heart trace and audits
would still not establish source units, matching fluid/mesh equations or
boundary laws, refinement, cross-solver agreement or clinical validity.
