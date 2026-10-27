# Persistent collision-source budget for reservoir coupling

Predeclare this synthetic research contract before implementation. The
collision-adjusted ledger can pass even when numerical collisions add or remove
mass. Add an optional limit on the accumulated sum of absolute **per-step
aggregate** channel collision mass changes, divided by channel interior mass
at the start of the accounting window. This prevents cancellation between time
steps, but it does not detect cancellation between different cells within a
step and is not a complete physical conservation proof. `None` preserves the
existing behavior; a finite specified relative limit must be in [0, 0.1]. Do
not silently impose a new default, change numerical thresholds or promote the
experimental coupler to clinical use.

A new coupled state starts an explicitly documented accounting window. The
ledger is part of the state and advances only when a coupled step is accepted
inside a trial, so cloning, failed trials, split trials and successful commits
obey transactional semantics. Expose its reference mass and accumulated
absolute source. A separate explicit restoration constructor must validate and
restore a supplied ledger; it must never silently start a new window. The
caller is responsible for saving and authenticating its provenance alongside
populations, collision mode, reservoir volumes and time. Creating a new state
is an explicit new window, not a restoration. Reject nonfinite/invalid limits,
ledger values or accumulation overflow. Reject a trial that would cross the
budget before returning a committable state, retaining the prior diagnostic
only; cancellation or failure never mutates the original. A budget already
exceeded by a restored state must fail before computation.

Test both collision modes: zero and invalid budgets, an exact passing limit,
rejection in the first and after a completed step, cancellation, immutable
original state, diagnostic progress, clone/split equivalence, budget enforcement
across committed segments, explicit restoration and malformed ledger rejection.
Compare the ledger independently against sums from returned step diagnostics.
Run the existing toolchain tests, strict Clippy and default dependency check.
Repeat the previously frozen reversed-flow holdout with an explicit 1e-8 budget
against the same inputs, reference and thresholds. Require every case to stay
below the absolute-source budget, pass all frozen numerical gates and produce
identical populations and step histories to the previous run; save the new
ledger values and hashes. Audit the actual per-step absolute sums independently
and retain all prior failures and evidence. The synthetic CPU-only scope,
previous legacy pressure failure and separate Beltrami failure remain open.
