# Three-stage pressure estimate: prospective manufactured comparison

The earlier static-mesh manufactured test found the recursive endpoint more
accurate than the optional linear two-stage estimate for every tested sequence.
This plan examines a **separate experimental output estimate** using three
consecutive midpoint pressure stages. It does not alter accepted pressure,
reaction, traction or solver history. Freeze this plan, solver, test and
independent auditor before examining results.

Interpolate the three stage pressures by a quadratic in time and evaluate at
the current endpoint. Stages must share pressure-node order and gauge. For
unequal positive steps, use the actual midpoint times. Limit the absolute sum
of interpolation weights to 32; more widely separated steps must return an
error rather than silently amplify stage perturbations. An estimate is available
only after three stages. This is not a pressure-error bound or a clinical claim.

Use the same static unit cube, exactly represented zero-velocity Stokes field,
material constants and linear spatial pressure as the previous manufactured
test. Use `g(t)=t²`, `t³`, `t⁴` and `sin(4.7 t)` in the pressure and midpoint
body force. Advance to one second with 4, 8, 16 and 32 equal steps, and with
the unequal sequence 0.1, 0.2, 0.3, 0.4 seconds. For each time history also
run a deliberately perturbed midpoint body force with scalar alternating
offsets of +1e-6 and -1e-6. These are physical forcing perturbations used as
a controlled numerical stress test, not an assumed noise model or FSI evidence.
Compare all estimates to the unperturbed analytic endpoint pressure.

Record pressure stages, recursive endpoints, two-stage and three-stage
estimates, velocity components, actual steps and solver residuals. An
independent auditor must reconstruct the time functions, perturbation,
interpolation weights and all L2 errors from the trace. Require maximum
stage-pressure and velocity-component errors below 1e-8, recursive midpoint
identity and both extrapolation formula residuals below 1e-12, clean quadratic
three-stage endpoint error below 1e-8 Pa, and clean cubic three-stage errors
to fall by a factor below 0.2 for each equal-step refinement. Report all
recursive, two-stage and three-stage errors, including unequal and perturbed
sequences. Do not require the new estimate to win, alter earlier gates, or
choose a threshold after seeing results.

This experiment measures an exactly represented synthetic static-mesh
pressure only. It cannot establish accuracy on moving geometry, nonlinear
flow, coupled FSI, patient anatomy or clinical predictions. A passing test
does not supersede the previously failed 3D/FSI gates.
