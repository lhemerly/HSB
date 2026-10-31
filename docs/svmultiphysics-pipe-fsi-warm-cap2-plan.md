# Higher multisecant update bound on the converted pipe

At iteration 24, the `0.5`-cap warm-start trial had a displacement residual of
`2.900971165e-7 m`, above `1e-9 m`; the `0.1`-cap warm trial at the same
iteration had `3.296209710e-5 m`. This observation motivates a separate,
post-observation trial with a `2.0` relative update-norm cap. It does not
prove that the cap alone explains either trajectory or that a larger cap is
stable.

Use the same mesh, initial state, physical inputs, warm fluid guess, base
relaxation, history depth, regularization, 30-iteration budget and all fluid,
solid, geometry and coupled acceptance gates as the `0.5`-cap experiment. Only
the configured update cap changes. The binary was rebuilt after adding the
separate filtered-history option; this trial selects the original regularized
normal-equation path, so the builds are not byte-identical. Record all
iterates and energy checks. If the step is
accepted, use the same independent audit; otherwise retain the failure. This
is not a blind experiment or an upstream or clinical validation.

## Observed result

The run exited without convergence after 30 iterations. All 30 structural
trials passed their energy gate. The final pressure change was `1.1429 Pa`,
under `5 Pa`, but displacement residual was `3.164506819e-8 m` against
`1e-9 m`. This was lower than the `6.952220299e-8 m` residual in the separate
`0.5`-cap run, but neither accepted a step. The
[receipt](evidence/svmultiphysics-pipe-fsi-warm-cap2-result.json) records the
log digest and limits.
