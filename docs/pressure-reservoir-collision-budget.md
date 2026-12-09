# Persistent collision-source budget

The experimental CPU channel/reservoir coupling now lets callers set
`CouplingLimits.maximum_relative_collision_source`. When set, a trial fails
before it can be committed if the accumulated sum of absolute **per-step
aggregate** collision mass changes exceeds the chosen fraction of the channel
interior mass at the beginning of the accounting window. This complements the
existing collision-adjusted mass ledger, which can balance even when collisions
introduce a numerical source. `None` disables the threshold; the ledger is still
tracked and numerical overflow is still rejected. Existing `CouplingLimits`
struct literals must explicitly supply the new optional field.

`CoupledState::new` starts a new accounting window. Its
`collision_source_ledger()` exposes the fixed reference mass and accumulated
absolute source. The ledger follows clones, successful trials, split commits
and failure rollback. `restore_with_source_ledger` restores it explicitly with
the channel and reservoirs; creating a new state starts a new window instead.
The caller must persist and authenticate the ledger with the populations,
collision mode, volumes and time. The constructor validates finite, positive
reference mass and finite nonnegative accumulation, but cannot prove the
provenance of caller-supplied checkpoint data.

The bound sums the absolute value of each step's **aggregate** collision change.
It prevents cancellation between steps, but opposite collision changes within
one step can still cancel across cells. It is therefore not a per-cell bound or
a complete physical mass-conservation guarantee. A rejected trial returns no
committable partial state; its last completed diagnostic remains uncommitted.

The [predeclared plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/pressure-reservoir-collision-budget-plan.md) covers both
collision modes, exact passing limits, zero and malformed budgets, rejection
before and after completed work, cancellation, split trials, explicit restore,
invalid checkpoint ledgers and numerical overflow. Tests also verify that a
committed split cannot reset the ledger and that the unmodified original state
survives failure. The [build record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-reservoir-collision-budget-build.json)
shows the affected unit/integration tests and strict Clippy passing on Rust
1.88 and 1.99, plus workspace, formatting and default-dependency checks.

The frozen reversed-flow holdout was rerun with a `1e-8` relative source
budget. All four cases passed their original numerical gates and the new
budget. The largest independently reconstructed absolute per-step source sum
was `7.23e-10` of initial channel mass; the 24³/1968 case was `1.08e-10`.
The [audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-reservoir-collision-budget-audit.json)
recomputes the budget from every saved step, checks source and binary hashes,
reproduces reference and mass checks, and verifies exact initial and final
populations and step histories against the previous holdout. The
[campaign record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-reservoir-collision-budget-holdout.json)
contains the full outcomes and hashes. Raw results and source snapshots are in
`data/direct-flow-validation/pressure-reservoir-holdout-v3`; the four-case
rerun took 40.30 s. The saved executable matches the current release binary.

This remains an opt-in, CPU-only synthetic coupling. It adds no per-cell source bound; a separate [GPU trial](pressure-reservoir-vulkan.md) now exercises the same budget on two small synthetic cases. A separate
[checkpoint format](pressure-reservoir-checkpoint.md) can preserve the ledger;
trusted persistence and authentication remain caller responsibilities. The earlier legacy
pressure-sensitivity and Beltrami pressure-refinement failures, general 3D
coupling and clinical validation remain open. All new work is local.
