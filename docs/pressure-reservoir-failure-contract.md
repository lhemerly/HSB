# Pressure-reservoir failure and cancellation contract

The experimental CPU two-reservoir coupling now offers
`trial_cpu_with_progress(steps, limits, cancelled)`. The existing
`trial_cpu` callback remains available. The new callback receives the number of
fully completed steps **in the current uncommitted trial**. It may be polled
multiple times, including from channel worker threads, and must be a pure,
thread-safe observation. During a partially completed coupled step, the count
remains at the previous whole step.

A failed trial returns its existing error and completed-step count, plus
`last_completed_diagnostic` when at least one whole trial step completed. The
diagnostic contains the recorded pressure, volume, exchange and mass checks;
it is **not a checkpoint or a committable state**. No failed trial returns a
partial channel/reservoir state. Cancellation after the last numerical step
still discards the trial before commit. The original committed populations,
reservoir volumes, collision mode and time remain unchanged; external callback
side effects cannot be rolled back and are prohibited by the contract.

The [fixed verification plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/pressure-reservoir-failure-contract-plan.md)
tests both legacy and corrected collision modes. It covers cancellation at zero,
after two steps and before final commit; numerical rejection after one
completed step; diagnostic agreement with a separately completed short trial;
exact replay, split and clone behavior; and unchanged committed state. Invalid
chamber law, reference pressure, volumes, unstressed volumes, tolerances,
out-of-range target pressure, pressure overflow and excessive work are
explicitly rejected. Existing mismatch and strict-acceptance tests remain.
This is a bounded failure matrix, not an exhaustive proof for every possible
numerical failure or concurrent caller.

The [source-bound build record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-reservoir-failure-build.json)
shows the coupling tests and strict Clippy passing on Rust 1.88 and 1.99, the
workspace check and formatting passing, and no optional 3D or GPU dependency
in the default normal dependency tree. The previous reversed-flow holdout was
rerun against the current source and release executable. All four numerical
cases passed their original gates, and the
[independent comparison](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-reservoir-failure-replay-comparison.json)
verified exact initial and final population hashes and every recorded step
history against the frozen earlier campaign. A separate
[mass and reference audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-reservoir-failure-replay-audit.json)
reproduced the rerun's checks. The [rerun record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-reservoir-failure-replay.json)
preserves source, binary and reference hashes; raw inputs, fields, logs and
source snapshots are in `data/direct-flow-validation/pressure-reservoir-holdout-v2`.
The four-case rerun took 40.13 s, with maximum process RSS about 24.4 MiB.

This work does not add automatic retry, timestep reduction, iterative interface
convergence, GPU coupling, patient data or clinical validation. The original
legacy coupling and Beltrami pressure-refinement failures remain preserved.
All new work is local.
