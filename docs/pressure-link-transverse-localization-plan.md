# Link-closure transverse-flow localization

This diagnostic examines the four already-used CPU link-closure trajectories;
it does not change their boundary conditions or acceptance gates. The inputs
are the regenerated fixtures and terminal populations in the local validation
directory. Require the recorded fixture hash comparisons and successful forward
replays before interpreting the result.

On the existing middle-half axial measurement region, partition cells by the
four equal intervals of normalized wall-normal coordinate. Independently
partition the same cells into four equal axial intervals. For each partition,
record the number of samples, signed transverse velocity mean, and its share of
the total squared transverse velocity (including the spanwise component). The
reference denominator is the norm of the analytic axial profile over the whole
measurement region, exactly as in the existing gate. Record the resulting total
ratio and verify it against the replay report and published audit. Also record
the signed and absolute component maxima. Empty partitions are reported rather
than filled or dropped; sums of partition energies must recover the total.

Apply the same fixed calculation to N=8 and all three N=16 timesteps. Preserve
input and script hashes and outputs. These observations can locate where the
tested transverse error occurs, but cannot establish its cause, justify tuning
to these reused cases, or establish anatomical or clinical validity. No solver
promotion or gate adjustment follows from this diagnostic.
