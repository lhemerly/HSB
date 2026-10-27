# Pressure-ledger transient diagnostic plan

Use the saved N=16 aligned and oblique fractional-pressure CPU and Vulkan
runs at 1x, 2x and 4x step counts. The oblique 1x data are in the holdout
archive; the other oblique data are in the timestep archive. Verify the
recorded run hashes, relevant output hashes and earlier independent audit
integrity before analysis. Existing failed sensitivity gates stay failed.

Reconstruct the mean pressure of the original interior cells at every step
from the initial shifted populations, the recorded per-port outward mass and
collision mass change. Track the port and collision contributions separately.
Compare the ledger endpoint with the independently summed final populations;
require agreement within 0.0001 Pa for each run. Compare the full CPU/Vulkan
time histories for each geometry and timestep within 0.001 Pa. Failure of either
check is an integrity failure, not physical success. Verify the first and
last ledger timestamps and cell/node indexing.

Investigate whether acoustic timing offers a plausible explanation for the
previous pressure-offset behavior. For each CPU history, report the sound speed
`h / (sqrt(3) dt)`, the approximate open-open fundamental period `2L/c`, and
the least-squares fit of a constant, linear trend and one sinusoid at that
frequency. Report the trend-only and full-model residual fractions, amplitude,
endpoints and cumulative port/collision components. The one-dimensional mode
is a heuristic: no-slip walls, end treatment, multimode propagation,
compressibility and variable relaxation are not modeled. A good fit is not
proof of causation, and a poor fit does not rule out acoustic effects. This is
post-hoc analysis of previously observed cases, not an independent holdout,
physical acceptance test, or solver correction.

Recompute the endpoint and selected intermediate samples using a separate
implementation and compare with the primary reconstruction to 1e-8 Pa. Save
the analysis, audit, source and input hashes, time, memory and all failures.
Use at most 180 s and 2 GiB RSS per process, 100 MiB per file and 1 GiB total
output. No patient, anatomical or clinical simulation follows.
