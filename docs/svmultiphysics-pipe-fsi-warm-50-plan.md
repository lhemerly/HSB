# Fifty-iteration multisecant pipe experiment

The [30-iteration warm-start trial](svmultiphysics-pipe-fsi-warm-fast-plan.md#observed-result)
reduced displacement residual to `6.952220299e-8 m` but missed the `1e-9 m`
absolute tolerance. This post-observation experiment repeats its `0.5`-cap
regularized multisecant settings, initial state and physical inputs with at
most 50 iterations. Aggregate sparse, structural, harmonic and Jacobian work
reservations are increased in proportion to the iteration allowance; individual
solve limits and every physical and convergence acceptance gate remain intact.

The rebuilt probe adds [actual update-size diagnostics](svmultiphysics-pipe-fsi-update-observation.md)
and includes the separate filtered-history option, but this run selects the
regularized normal-equation path. The builds are not byte-identical. Limit wall
clock to two hours. If a step is accepted, apply the unchanged independent
reassembly audit. A failed or timed-out run is not a completed simulation; a
successful step still would not verify physical units or upstream equivalence.
