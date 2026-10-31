# Filtered multisecant converted-pipe experiment

The [filtered-history strategy](filtered-multisecant.md) passed its synthetic
linear and finite-strain coupling fixtures. This separate full-pipe trial
compares it with the larger-cap warm-started multisecant experiment: use the
same inputs, warm fluid guess, base relaxation `0.02`, depth `6`, displacement
update cap `0.5`, work reservations, 30-iteration limit and physics acceptance
gates. Replace the regularized normal-equation history solve with the filtered
least-squares solve, using a relative column filter of `1e-3`.

Record each tentative iterate, sparse iteration count and solid energy trial.
If the step is accepted, apply the unchanged independent audit; otherwise
record its failure or timeout. This is a post-observation experiment; acceptance
would not establish verified units, upstream agreement or clinical validity.

## Observed result

The run exited without convergence after 30 iterations. All 30 structural
trials passed their energy gate. The final pressure change was `0.4705 Pa`,
under `5 Pa`, but displacement residual was `6.866124440e-8 m` against
`1e-9 m`. This is close to the `6.952220299e-8 m` residual in the unfiltered
`0.5`-cap run, and does not establish a material improvement from filtering on
this case. No step was accepted. The
[receipt](evidence/svmultiphysics-pipe-fsi-filtered-result.json) records the
log digest and limits.
