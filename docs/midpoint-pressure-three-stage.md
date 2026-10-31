# Three-stage midpoint pressure estimate

The experimental `tetra_p2::pressure_estimate::estimate_endpoint_quadratic`
uses three consecutive midpoint pressure fields and their step durations to
extrapolate to the latest endpoint. It supports unequal steps and rejects
interpolation weights whose absolute sum exceeds 32. The caller must ensure
node and gauge correspondence. This is an **optional output estimate**; it
does not alter accepted pressure, reaction, traction, checkpoints or solver
convergence. It is not available before the third stage.

An analytic unequal-step preflight caught incorrect interpolation weights in
the first implementation. That run and its unused trace are retained in the
local validation record. The corrected formula and the unchanged
[manufactured comparison plan](midpoint-pressure-three-stage-plan.md) were
frozen before the reported rerun.

The fixed-mesh Stokes comparison completed 40 runs: four time histories,
five timestep sequences and both clean and deliberately alternating midpoint
forcing perturbations. All predeclared checks passed. The maximum stage
pressure error was 7.50e-16 Pa, maximum absolute velocity component was
7.82e-17 m/s, and the largest observed sum of absolute three-stage weights
was 5.4. Clean quadratic endpoint errors were below 2.2e-15 Pa; clean cubic
errors decreased by a factor of 0.125 at each equal-step refinement.

The result is mixed. L2 pressure error over the 27 mesh vertices, in Pa:

| Clean time history | Steps | Recursive | Two-stage | Three-stage |
| --- | ---: | ---: | ---: | ---: |
| Cubic | 4 | 5.84e-2 | 1.46e-1 | 3.65e-2 |
| Cubic | 32 | 9.13e-4 | 2.68e-3 | 7.13e-5 |
| Quartic | 32 | 1.83e-3 | 5.25e-3 | 2.75e-4 |
| Sinusoidal | 4 | 2.51e-1 | 4.23e-1 | 5.39e-1 |
| Sinusoidal | 32 | 3.37e-3 | 1.00e-2 | 2.18e-4 |
| Sinusoidal | Unequal | 8.99e-1 | 4.98e-1 | 1.48 |

For quadratic pressure with the prescribed alternating midpoint forcing
offset, the 32-step errors relative to the unperturbed analytic endpoint were
7.97e-5 Pa for the recursive value and 4.36e-6 Pa for the three-stage value.
The perturbations are changes to the applied forcing, not a validated model
of numerical noise. They do not establish robustness in other conditions.

The [independent audit](evidence/midpoint-pressure-three-stage-audit.json)
recomputes the analytic field, interpolation weights and errors for every
recorded step; six altered traces were rejected. The complete
[compressed trace](evidence/midpoint-pressure-three-stage-trace.json.gz) can
be audited independently:

```sh
gzip -dc docs/evidence/midpoint-pressure-three-stage-trace.json.gz > /tmp/heart-midpoint-three-stage.json
python3 scripts/audit_midpoint_pressure_three_stage.py /tmp/heart-midpoint-three-stage.json /tmp/heart-midpoint-three-stage-audit.json
```

These results do not establish which estimate is more accurate in general.
The experiment is limited to a static-mesh, zero-velocity manufactured Stokes
field; it does not validate moving geometry, nonlinear flow, coupled FSI,
patient anatomy or clinical predictions. Earlier FSI gates remain failed.
