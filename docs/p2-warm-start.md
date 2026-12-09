# Experimental P2 warm start

An opt-in backward-Euler ALE Stokes trial can use a P2 velocity and P1
pressure as its sparse linear-solver initial guess. The guess is a hint in the
endpoint model's node order; it does not replace the old fluid state or change
the constraint, residual, work or energy acceptance checks. The opt-in
`trial_hyperelastic_step_warm_inspected` matching-interface FSI entry point
reuses the previous fluid coupling iterate as that hint. It currently rejects
midpoint and non-Stokes modes. Existing entry points retain their cold-start
behavior. Iteration observations include the fluid sparse-iteration count.

The [test plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/p2-warm-start-plan.md) covers an exact sparse initial guess,
invalid lengths and nonfinite guesses, cancellation, and a changed-geometry
ALE case. In that case the cold, preceding-solution and exact-solution hints
used 15, 13 and 0 GMRES iterations respectively. On one finite-strain FSI
fixture, cold fluid solves used `[28, 28, 28]` iterations and warm solves used
`[28, 14, 14]`, while accepted fields and energy checks agreed within the test
limits ([fixture receipt](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/p2-warm-start-fixture.json)). These are
single synthetic measurements; they do not establish a general speedup or
resolve full-pipe coupling convergence. Row scaling and ILU factorization are
still performed for each solve.
