# Characteristic-boundary linear reference follow-up

The [first linear reference plan](elastic-cavity-linear-reference-plan.md) used
an explicit endpoint pressure difference divided by port resistance. Its RK4
step was selected only from the wave CFL; the endpoint volume mode introduces a
faster timescale `RP*C'*dx`. The resulting overflow and failed report
serialization are preserved in
[the failure record](evidence/elastic-cavity-linear-reference-failed.json).
No output from that attempt qualifies as reference evidence.

Retain the same PDE, circuit, wall compliance, initial state, sample times,
256/512/1024/2048 grids, timestep halving control, thresholds, archived
trajectory and provenance requirements. Change only the independent numerical
boundary approximation and JSON scalar handling. Approximate the outgoing
characteristic at the first/last interior face using `Z=sqrt(L'/C')`; enforce
`q_left=(p0-p_cell_left+Z*q_first)/(RP+Z)` and
`q_right=(p_cell_right+Z*q_last-p1)/(RP+Z)`. These enforce the resistor law
at a characteristic boundary state; the adjacent cell/face approximation
must converge under the unchanged refinement gate. Keep time integration
explicit RK4 with the prescribed wave-CFL step and preserve all conservation
and equilibrium checks. Reject any nonfinite state explicitly.

This is a new numerical reference candidate, not a correction of the archived
failed result. Compare production only if every independent-reference gate
passes, and retain a failure if it does not. A passing linearized reference is
still not an independent nonlinear or anatomical solution.
