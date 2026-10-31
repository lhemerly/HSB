# Multisecant converted-pipe FSI experiment

The fixed-relaxation pipe trial failed structural energy acceptance. A
[bounded Aitken run](svmultiphysics-pipe-fsi-aitken-plan.md) passed that point
but remained far above its displacement tolerance after ten iterations. This
separate, post-observation experiment tests the experimental
[multisecant update](multisecant-fsi-plan.md) on the same full-pipe initial
state and numerical inputs.

Use base relaxation `0.02`, history depth `6`, regularization `1e-10`, and a
componentwise update cap of `0.1` times the current maximum residual. Allow at
most 30 iterations and the same aggregate and per-solve work reservations as
the Aitken plan. Preserve every original structural and coupled energy,
pressure-iteration, displacement, geometry, kinematic and algebraic acceptance
limit. Record tentative iterates and structural energy terms; a failed solve
must not be recorded as an accepted step. If accepted, run the original
independent solid and interface-force audit with no relaxed physics thresholds.

These parameters were chosen after observing earlier trials. Success would be
one bounded coupled step in arbitrary consistent numerical units, not evidence
of physical units, upstream solver agreement, convergence under mesh or
timestep refinement, general FSI accuracy or clinical validation.

## Observed result

The run exited with a nonconvergence error after 30 iterations. All 30
structural trials passed their energy gate, but the final displacement residual
was `1.446369394e-5 m` against `1e-9 m`, and the pressure change was
`43.28793179112836 Pa` against `5 Pa`. No coupled step was accepted. The
[receipt](evidence/svmultiphysics-pipe-fsi-multisecant-result.json) records
the log digest and limitations.
