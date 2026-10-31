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
