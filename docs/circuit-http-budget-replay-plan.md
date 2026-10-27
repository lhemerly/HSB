# HTTP work-budget replay after the first attempt

The first full HTTP test under the [original plan](circuit-http-plan.md) did
not pass all nine cases with 200,000 allowed attempts per run. The nominal
baseline was reported as failed; the archived local trajectory used 163,188
accepted and 37,634 rejected steps, a total of 200,822. Its candidate
differences are withheld when the baseline fails. This was a work-budget
failure, not evidence that the numerical gates passed at 200,000 attempts.

Before repeating the full experiment, fix two runs of the same nine-case
manifest through the in-process authenticated HTTP router: retain the 200,000
attempt limit as a failure/control, and use 250,000 for a separate retry. Both
remain inside the predeclared aggregate service cap of 2.4 million attempts
and 60 million attempt-times-graph-size. Do not change the solver tolerances,
comparison acceptance gates, inputs, samples, or output criteria. Preserve the
200,000 response including all individual statuses and absent differences.
For 250,000 require all nine numerical passes and compare all trajectories and
summaries to the prior local bundle using the original plan's tolerances.
Independently check normalized input hashes, schema, errors and no persistence.
Record source, exact binary, logs, outputs, time and RSS for both runs.

Use the same resource limits, synthetic-only scope and clinical/3D limitations
as the original plan. This work-budget increase does not change historical
failed outcomes or establish clinical validity. No remote deployment, upload
or publication is authorized.
