# Saved exchange-step trend: sampling and initialization diagnostic

Freeze this plan before computing the diagnostic. The prior 512-cell CPU and
Vulkan exchange study passed its fixed sensitivity checks but had increasing
pressure and channel-flow errors against its linear reference. Its channel
observations are interval-averaged flows associated with different midpoint
times for the three exchange intervals; the sampled compartment pressures and
vessel ports are at the shared step-end time. Do not change the original
campaign, its gates, or its archived outputs.

For each of the three archived CPU and GPU cases, verify the report, initial and
final field hashes against the campaign and the independently audited reference.
Reconstruct initial physical density, pressure and velocity from every stored
f32 population and f32 lattice weight, using each case's own SI conversion.
Measure initial pressure error against the prescribed linear pressure profile,
initial velocity magnitude and both boundary mean pressures. Report signed
initial pressure errors and pairwise initial-field pressure differences. Do not
attribute later errors to these initial deviations without a controlled rerun.

At each of the four phase endpoints, retain signed errors of left/right and
difference pressures, each of the two channel flows, and each 1D port flow
against the prior reference at its declared sampling time. For each adjacent
step-count pair, calculate the actual signed channel-flow change, the linear
reference channel-flow change due to the two different midpoint times, and
the residual after subtracting that reference change, separately for inlet and
outlet. Also report the original raw maximum and the residual maximum in
`1e-7 m³/s` units, the ratios where defined, and the largest reference-time
contribution. These are model-based decompositions, not proof that the
nonlinear channel's instantaneous time derivative equals the reference.
Record all reference midpoint times and endpoint time mismatches. Pressure
errors and vessel errors are assessed at shared endpoint times; the same
midpoint correction must not be applied to them.

Independently recompute the seed moments using an implementation that reads
binary floats cell by cell, verifies direction ordering, and compares every
reconstructed value with the array implementation. Independently recompute
all signed phase and midpoint decomposition quantities from the saved reports
and reference without importing the diagnostic implementation. Check source,
report, field, reference and prior-audit hashes and the preserved original
failed vessel gate. Report diagnostic integrity separately from the prior
scientific verdict. Source-bind the scripts, plan and data; retain the exact
observed trend even if the decomposition is inconclusive. Each process <=120 s
and 2 GiB RSS, total <=1800 s and <=1 GiB output. This is a diagnostic on an
already observed synthetic case, not new holdout, nonlinear, anatomical or
clinical validation.
