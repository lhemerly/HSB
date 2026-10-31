# Bounded finite-strain FSI sequence

The [converted-pipe experiment](svmultiphysics-pipe-fsi-warm-80-plan.md#observed-result)
accepted and independently audited one numerical step. The upstream reference
is at the fifth step, so a future comparison requires correctly continuing the
fluid and solid states, not repeating the initial state or merely changing a
timestamp.

Add a separate standalone sequence driver for one to five equal backward-Euler
Stokes steps using constant supplied loads and the extended warm inspected
entry point. Rebuild each endpoint fluid model and bind the accepted state
before advancing the next step. Require unchanged old/new external structural
loads, retain every per-step work and physical acceptance check, and reject
sequence work-reservation overflow. Iteration and structural observers receive tentative trials, and a step
observer receives each accepted step and its actual old solid and fluid
states and rebound endpoint fluid state; callback side effects are not rolled back if a
later step fails. No partial sequence is described as complete.

Use a bounded synthetic fixture to check five consecutive times and state
continuity, cancellation, observer failure, invalid step counts, unequal loads,
and overflow. This sequence path is not connected to mortar, circulation or
checkpoints. It does not itself establish reference units, matched physics,
a five-step pipe solution, cross-solver agreement or clinical validation.
