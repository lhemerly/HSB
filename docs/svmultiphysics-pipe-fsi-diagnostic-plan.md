# Converted-pipe FSI energy failure diagnostic

The first [coupled pipe probe](svmultiphysics-pipe-fsi-probe-plan.md) stopped
at structural energy acceptance after its first fixed-point update. Rerun the
same inputs, fixed relaxation, iteration limit, timestep, work budgets and
acceptance tolerances with a structural-trial callback that records the energy
residual, initial/final kinetic and strain energies, endpoint-force work and
free equilibrium residual **before** the acceptance decision. The callback
does not alter or expose the candidate state. This is a diagnostic repeat after
observing a failure, not a blind validation and not a new acceptance gate.

Record the exact outcome and all observed iterations even if the repeat fails.
Do not increase the energy tolerance or call a failed trial accepted to obtain
an output. If the repeat passes the unchanged gates, apply the original plan's
independent field audit. The model, unit and upstream-comparison limitations in
the original plan still apply.
