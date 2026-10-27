# Oblique wall-aware ghost failure probe

Independently replay the failed N=16 half- and quarter-step wall-aware f64
cases from the same archived inputs and coefficients. Preserve the original
failed runs. Instrument the existing 64-step population/Mach sampling only:
at the first sampled nonfinite or nonpositive population, save the preceding
and sampled states and record the sample index, offending dense cell,
population direction, whether that cell is a pressure ghost, finite minimum,
counts and sampled Mach where finite. This detects the first **sampled**
failure, not necessarily the first invalid intermediate step.

Independently reconstruct that sampled step with the already-used component
f64 implementation, compare all finite populations within
`1e-12 + 1e-9 * max(abs(reference), abs(replay))`, and independently inspect
the recorded location and population. Verify that the initial inputs, modified
ghosts and ratios match the failed campaign. Require reproducible sampled
population failure at each setting; retain unexpected completion or other
errors rather than relabeling them. Preserve hashes, source snapshots, logs and
compressed sample states. This is a failure diagnostic, not a corrected run,
clinical result or causal proof. Limits: <=180 s and 2 GiB RSS per process,
<=100 MiB/file, <=8 MiB output, >=24 MiB workspace disk before each process.
