# Manufactured unsteady midpoint pressure comparison

The [fixed plan](midpoint-pressure-manufactured-plan.md) compares the
recursive endpoint pressure and the optional two-stage estimate against an
analytic pressure field on a static unit-cube P2/P1 mesh. The imposed velocity
is zero, and the pressure is spatially linear with quadratic, cubic or
sinusoidal time dependence. This is an exactly representable manufactured
Stokes problem, not a moving-wall or FSI reference.

All declared checks passed. The maximum stage-pressure error was 6.67e-16 Pa,
the maximum absolute velocity component was 7.14e-17 m/s, and the maximum endpoint
reconstruction residual was 5.56e-17 Pa. The quadratic two-stage error reduced
by a factor of 0.25 at each equal-step refinement. The recursive quadratic
endpoint error at the even-step levels stayed below 3e-15 Pa because of a
special cancellation for this time history.

The recursive endpoint was **more accurate on every tested sequence**. The
table shows pressure L2 error over the 27 mesh vertices, in Pa:

| Time function | Steps | Recursive | Two-stage |
| --- | ---: | ---: | ---: |
| Quadratic | 2 | 1.88e-15 | 2.34e-1 |
| Quadratic | 8 | 1.81e-15 | 1.46e-2 |
| Quadratic | 32 | 2.96e-15 | 9.13e-4 |
| Cubic | 2 | 2.34e-1 | 4.67e-1 |
| Cubic | 8 | 1.46e-2 | 4.02e-2 |
| Cubic | 32 | 9.13e-4 | 2.68e-3 |
| Sinusoidal | 2 | 1.78e-1 | 5.79e-1 |
| Sinusoidal | 8 | 9.68e-3 | 3.30e-2 |
| Sinusoidal | 32 | 6.00e-4 | 1.87e-3 |

The unequal-step sequence also favored the recursive value for each function;
all levels and checks are in the [independent audit](evidence/midpoint-pressure-manufactured-audit.json).
The auditor recomputes the exact field, stage and endpoint reconstruction,
two-stage formula, errors and fixed gates from every recorded field. It rejected
six corrupted traces. The full [compressed trace](evidence/midpoint-pressure-manufactured-trace.json.gz)
is reproducible with the checked-in test and may be independently re-audited:

```sh
gzip -dc docs/evidence/midpoint-pressure-manufactured-trace.json.gz > /tmp/heart-midpoint-manufactured.json
python3 scripts/audit_midpoint_pressure_manufactured.py /tmp/heart-midpoint-manufactured.json /tmp/heart-midpoint-manufactured-audit.json
```

This reference demonstrates that the two-stage estimate is not generally
more accurate, despite its lower stopping-threshold sensitivity in the
[earlier post-hoc FSI comparison](objective-midpoint-pressure-estimate.md).
It remains optional and is not used as the solver state. The original FSI
refinement failures and validation gaps are unchanged. This case does not
establish behavior for moving meshes, nonlinear flow, patient anatomy or
clinical predictions.
