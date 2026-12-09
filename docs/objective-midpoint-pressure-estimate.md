# Exploratory midpoint stage-pressure estimate

The new `tetra_p2::pressure_estimate::estimate_endpoint` function extrapolates
two consecutive midpoint pressure stages to the later endpoint, including
unequal positive step durations. It is an **optional output estimate**: it does
not change the accepted pressure, velocity, reaction, interface history,
checkpoint or convergence decisions. Callers must supply consistent pressure
node order and gauge. It is unavailable for the first stage.

The recursive endpoint reconstruction has a neutral alternating mode: if only
the prior endpoint pressure is perturbed by `e` while the midpoint solution is
held fixed, the next reconstruction differs by `-e`. Two-stage extrapolation
does not recursively carry that prior endpoint perturbation, but it can have
its own discretization and stage errors. This observation does not establish
the cause of the earlier FSI pressure sensitivity.

The [predeclared post-hoc analysis](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/objective-midpoint-pressure-estimate-plan.md)
reconstructed midpoint stages from the archived fixed-mesh synthetic trajectory.
It uses only the 2-, 4-, 8- and 16-step levels; the original five-level gates
are unchanged. The independently audited results are:

| Pressure-iterate limit | Last adjacent refinement ratio, recursive | Last adjacent refinement ratio, two-stage | 8-to-16-step difference, recursive | 8-to-16-step difference, two-stage |
| --- | ---: | ---: | ---: | ---: |
| 1e-8 Pa | 1.365 | 0.249 | 1.423e-7 Pa | 4.317e-7 Pa |
| 1e-9 Pa | 0.244 | 0.243 | 2.519e-8 Pa | 4.257e-7 Pa |
| 1e-11 Pa | 0.250 | 0.243 | 2.576e-8 Pa | 4.250e-7 Pa |

At 16 steps, the 1e-8/1e-9 profile difference is 1.584e-7 Pa for recursive
pressure and 5.113e-9 Pa for the two-stage estimate. The 1e-9/1e-11 difference
is 2.771e-9 Pa and 5.855e-10 Pa, respectively. On this already observed
fixture, the two-stage values are less sensitive to the tested stopping
thresholds but have larger adjacent timestep differences. Neither observation
identifies the more accurate endpoint pressure without an independent reference.

The compact [input](evidence/objective-midpoint-pressure-estimate-input.json),
[results](evidence/objective-midpoint-pressure-estimate-result.json) and
[independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/objective-midpoint-pressure-estimate-audit.json)
retain the extracted endpoint trajectories, calculated values and digest of the
original local trace. The auditor compares that extraction against the original
trace when it is available; the compact file alone does not prove its origin.
The auditor also rejects six altered inputs or outputs. Rust tests cover
unequal steps, invalid inputs, a quadratic convergence example and the archived
fixture. The source trace and frozen plan remain in the local validation record.

A subsequent direct replay recorded the actual stage pressures for all 93
accepted steps in the original profiles. Its endpoint pressures matched the
archived trajectory exactly, and its directly observed two-stage estimates
matched the reconstructed-stage estimates within 2.78e-17 Pa. The
[direct-stage audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/objective-midpoint-pressure-estimate-direct-audit.json)
records the checks and the replay digest; the full replay trace is kept in the
local validation record. This confirms the reconstruction for this fixture,
not the accuracy of either endpoint estimate.

The original pressure-refinement and sensitivity failures remain failures.
This exploratory reconstruction does not establish temporal error, spatial
convergence, general 3D/FSI accuracy, anatomical validity or clinical use.
In a later [manufactured unsteady pressure comparison](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/midpoint-pressure-manufactured.md),
the recursive endpoint was more accurate for all tested sequences. The
two-stage estimate remains optional and is not promoted to solver state.
