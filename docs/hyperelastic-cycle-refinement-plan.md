# Synthetic finite-strain cycle time refinement

This prospective comparison reuses the already observed
[32-step run](hyperelastic-active-cycle-plan.md#observed-result) as its coarse
case and specifies two new runs before their outcomes are known. It studies
only the same synthetic passive-wall FSI fixture with time-varying 0D chamber
elastance. It does not test active myocardial stress, an anatomical heart,
spatial convergence, cycle-to-cycle periodicity or clinical accuracy.

Run 64 and 128 steps for the same `0.008 s` period, fixed eight-cell
MacCormack network, objective velocity tolerance `5e-9 m/s`, displacement
tolerance `1e-15 m`, and all other model inputs unchanged. The source and
executable must match the 32-step predeclared record. Preserve complete and
partial traces and independently audit each completed 3D/0D/1D trajectory.
The model inputs embedded in all traces must match exactly apart from step
count and observations. A timeout or failure is recorded as incomplete.

The [comparison script](../scripts/audit_hyperelastic_time_refinement.py)
compares 32-to-64 and 64-to-128 maximum differences at shared times for port
pressure, compartment volume, solid displacement and velocity, fluid
velocity, objective wall velocity and fluid pressure. It requires each
64-to-128 difference to be no larger than the 32-to-64 difference or its
predeclared numerical floor (`1e-12 Pa` for pressure, `1e-23 m³` for volume,
`1e-18 m` for displacement, `1e-15 m/s` for velocity). It also reports the
differences divided by each pair's sampled peak; these ratios are descriptive,
especially for nearly zero fields. Passing this reduction check is not an
error bound or proof of convergence order. A failure remains a failure even
if a different tolerance might pass.

The overall experiment requires both new runs to complete, their independent
finite-strain/flow and discrete network audits to pass, and all shared-time
reduction checks to pass. Otherwise retain the evidence and report the exact
failed or incomplete gates. Each run has a 7200-second wall-time limit.

## Observed result

The [frozen record](evidence/hyperelastic-cycle-refinement/predeclared.json)
identifies the previously tested solver source and binary, the prospective
protocol commit and the reused 32-step trace. Both new runs completed. Their
independent finite-strain/flow and network audits passed; raw traces, event
streams, logs and audit reports for [64 steps](evidence/hyperelastic-cycle-refinement/cycle-64-audit.json)
and [128 steps](evidence/hyperelastic-cycle-refinement/cycle-128-audit.json)
are preserved in the same evidence directory. Compressed traces were checked
against audit hashes and their event streams against complete observations.

All seven shared-time reduction checks passed in the
[comparison](evidence/hyperelastic-cycle-refinement/comparison.json). For
32-to-64 and 64-to-128 steps respectively, the largest fluid-velocity
differences were 3.09% and 1.57% of the sampled peak; fluid-pressure
differences were 0.0283% and 0.0191%. The corresponding solid-velocity
differences were 4.34% and 4.18%, and wall-velocity differences were 4.34%
and 4.18%. The small decrease in solid and wall velocity differences leaves
their time-step sensitivity material; these percentages are not error bounds.
The [comparison guard tests](evidence/hyperelastic-cycle-refinement/audit-guards.txt)
accepted a valid synthetic series and rejected incompatible metadata, wrong
times, non-finite input, incomplete traces and growing pressure differences.
