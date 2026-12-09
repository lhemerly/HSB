# Bounded finite-strain FSI sequence

`trial_hyperelastic_sequence_inspected` advances one to five equal
backward-Euler Stokes steps on the standalone finite-strain matching interface
with constant supplied loads. It constructs and binds each accepted endpoint
fluid model before the next step. Iteration and structural observers receive
tentative trials; a step observer receives the accepted step and its actual
previous solid state. The companion `trial_hyperelastic_sequence_full_inspected`
also supplies the actual old fluid and rebound endpoint fluid states to that
observer. Callback effects are not rolled back if a later step
fails, and a partial sequence is not reported as complete.

The [plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/hyperelastic-fsi-sequence-plan.md) covers work-reservation overflow,
invalid counts or varying loads, cancellation, and observer failure. The
bounded fixture completed five consecutive steps and checked time,
solid displacement, velocity, acceleration and force continuity, as well as
fluid velocity, pressure, momentum residual and mesh continuity; its tentative
observers were called for each step. All four coupling regression tests and
the circulation-feature build passed. This path is not wired to mortar,
circulation or checkpointing, and it does not establish a five-step pipe
solution, reference-unit provenance, matched physics, cross-solver agreement or
clinical validity.

A separate [nonlinear-fluid sequence](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/hyperelastic-nonlinear-fsi-sequence.md)
supports the same bounded matching-interface state handoff without the
Stokes-only coupling-iterate warm start.
