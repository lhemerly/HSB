# Every-step oblique ghost-failure chronology

Replay the same N=16 half- and quarter-timestep wall-aware f64 cases from the
saved initial states through the previously recorded first invalid **64-step
sample**. Inspect all populations and Mach after every step, recording a
compact per-step trace, the first observed nonpositive/nonfinite population,
and the first observed Mach above 0.15. Record the exact state immediately
before and after the first invalid step. Continue only to the already saved
invalid sample so that the instrumented replay can be compared with that
archived state; this continuation does not make the invalid trajectory valid.

Independently reconstruct the first-invalid step using the component f64
implementation and verify its location, population and trace ordering. Compare
the final sampled state with the earlier saved failure state using
`1e-12 + 1e-9 * max(abs(a), abs(b))` per finite population. Verify input,
source and probe hashes; retain all source snapshots, compressed first and
sampled states, traces, resources and any failures. Positivity and Mach checks
cover each replayed timestep only; they do not determine the mathematical
cause of instability or validate a boundary. Limits: <=180 s and 2 GiB RSS per
process, <=100 MiB/file, <=8 MiB total output and >=24 MiB free before each
process. No GPU, anatomical or clinical result follows.
