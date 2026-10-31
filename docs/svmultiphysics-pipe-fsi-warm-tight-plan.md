# Tighter fluid linear solve on the converted pipe

In the warm-started `0.5`-cap multisecant run, displacement residual was
`6.952220299e-8 m` at iteration 30 and `6.690093609e-8 m` at iteration 31;
pressure change was already below `5 Pa`. This motivates a separate test of
whether linear-solve accuracy affects the later coupling trajectory. The
algebraic fluid residual and interface displacement residual are different
quantities, so their tolerances cannot be compared numerically. The plateau
is not proof that the fluid solve is the cause.

Use the same mesh, initial conditions, physical inputs, base relaxation,
history depth, regularization, `0.5` update cap, warm guess, 30-iteration
limit, and individual and aggregate work reservations as the earlier
30-iteration warm experiment. Tighten the fluid sparse solver's relative
residual target from `1e-9` to `1e-11`; retain the original algebraic and all
physical convergence and acceptance checks. This source also contains the
separate filtered-history option and update-size diagnostics, but selects the
regularized history path. It is a different binary. Record every iteration,
fluid iteration count, update ratio, and failure. If accepted, apply the
unchanged independent audit. This post-observation experiment does not verify
physical units, upstream agreement or clinical validity.

## Observed result

The run exited without convergence after 30 iterations. All 30 structural
trials passed their energy gate. The final pressure change was `0.108 Pa`,
below `5 Pa`, but displacement residual was `2.734432897e-8 m` against
`1e-9 m`. This was lower than the `6.952220299e-8 m` residual in the separate
`1e-9` fluid-solve-target run, but neither accepted a step and the builds were
not identical. The
[receipt](evidence/svmultiphysics-pipe-fsi-warm-tight-result.json) records the
log digest and limits.
