# Coupled midpoint pressure under a cubic ramp

The [predeclared experiment](objective-midpoint-cubic-pressure-plan.md) ran the
existing curved-interface synthetic Stokes/structure fixture with cubic
endpoint port pressures, 4/8/16 equal steps and three pressure-iterate limits.
The midpoint solver interpolates supplied endpoint tractions, so this is not
an exact evaluation of the cubic load at the midpoint. All nine trajectories
and the six same-input final-step trials completed.

The independent audit found that all declared refinement and sensitivity
**indicators** passed. This does not establish pressure accuracy. In particular,
the stage-based estimates had much larger absolute timestep differences than
the recursive pressure, making their relative sensitivity thresholds much
larger. At the 1e-9 Pa iterate limit, nodal L2 pressure differences were:

| Endpoint value | 4-to-8 steps | 8-to-16 steps | Ratio |
| --- | ---: | ---: | ---: |
| Recursive | 1.658e-6 Pa | 4.106e-7 Pa | 0.248 |
| Two-stage | 7.965e-2 Pa | 2.401e-2 Pa | 0.301 |
| Three-stage | 1.523e-2 Pa | 8.931e-3 Pa | 0.587 |

At 16 steps the 1e-9/1e-11 Pa profile differences were 1.713e-8 Pa for the
recursive value, 1.442e-9 Pa for the two-stage estimate and 2.263e-9 Pa for
the three-stage estimate. The smaller threshold sensitivities must be read
alongside the much larger adjacent timestep differences above. Neither is an
exact error. The independently checked stage reconstruction and estimator
formulae agreed within 5.56e-17 Pa.

A separate post-hoc [difference decomposition](evidence/objective-midpoint-cubic-attribution.json)
compared the 1e-9 and 1e-11 profiles at 16 steps. The full-trajectory pressure
difference was 1.713e-8 Pa; changing only the final step from the same prior
state produced a 3.394e-10 Pa difference. The remainder associated with
different prior trajectories had norm 1.747e-8 Pa. Vector components can
cancel, and this decomposition does not establish a unique cause.

The [audit](evidence/objective-midpoint-cubic-pressure-audit.json) checks the
saved iteration observations, pressure schedule, interface limits, stage
identity, estimator formulae and indicators. A supplementary check covers
endpoint shapes and same-input trial times; six inconsistent traces were
rejected. The full compressed trace is split into five ordered files listed in
the [parts manifest](evidence/objective-midpoint-cubic-trace-parts.json). To
reconstruct and audit it from the repository root:

```sh
cat docs/evidence/objective-midpoint-cubic-trace.json.gz.part-* | gzip -dc > /tmp/heart-midpoint-cubic.json
python3 scripts/audit_objective_midpoint_cubic_pressure.py /tmp/heart-midpoint-cubic.json /tmp/heart-midpoint-cubic-audit.json
python3 scripts/check_cubic_pressure_shapes.py /tmp/heart-midpoint-cubic.json
```

This single synthetic history has no independent exact FSI pressure reference.
It does not supersede the earlier failed gates or establish general moving-mesh
accuracy, anatomical validity or clinical use. The stage-based estimates
remain optional and do not change accepted solver state.
