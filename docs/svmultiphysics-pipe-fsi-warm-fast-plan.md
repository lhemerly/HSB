# Larger multisecant update cap on the converted pipe

The cold multisecant run with cap `0.1` had a displacement residual of
`5.709420538e-5 m` after 20 iterations, still above the `1e-9 m` absolute
threshold. A warm-started run with the same cap is in progress. The residual
trend suggests that the original cap may limit progress, but does not establish
why this nonlinear iteration converges slowly.

This separate, post-observation trial uses the warm-start experiment's source
inputs, work budgets, acceptance gates, depth, regularization, initial
relaxation, and 30-iteration limit, but raises the maximum update norm from
`0.1` to `0.5` times the maximum residual. This can be less stable: retain and
report any energy, geometry, algebraic or convergence failure. Record every
iteration and the fluid sparse iteration count. An accepted step requires the
same independent audit as the other experiments; it would still not establish
matched physical units, external solver agreement or clinical validity.

## Observed result

The run exited without convergence after 30 iterations. All 30 structural
trials passed their energy gate. The final pressure change was `0.4754 Pa`,
under the `5 Pa` limit, but displacement residual was `6.952220299e-8 m`
against the `1e-9 m` absolute tolerance. No step was accepted; see the
[receipt](evidence/svmultiphysics-pipe-fsi-warm-fast-result.json) for the log
digest and limitations.
