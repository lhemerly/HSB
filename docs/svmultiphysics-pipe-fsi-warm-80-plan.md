# Eighty-iteration multisecant pipe experiment

The [50-iteration warm-start trial](svmultiphysics-pipe-fsi-warm-50-plan.md#observed-result)
reached displacement residual `1.048345056e-9 m` at iteration 49 but did not
meet the `1e-9 m` tolerance in 50 iterations. This post-observation experiment
uses the [extended standalone entry point](hyperelastic-fsi-extended-iterations.md)
with a maximum of 80 iterations, the same `0.5`-cap regularized multisecant
settings, initial state and physical inputs. Increase aggregate work
reservations in proportion to the iteration allowance, while preserving every
per-solve limit and physical and convergence acceptance gate.

Record update sizes and set a two-hour wall-clock limit. If a step is accepted,
apply the unchanged independent reassembly audit. Failure or timeout does not
constitute a completed simulation. Even one accepted step would not establish
physical units, upstream equivalence or clinical validity. The source was
rebuilt to call the explicit extended entry point.
