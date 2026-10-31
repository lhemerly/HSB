# Observing objective FSI runs

`run_objective_observed` and `continue_objective_run_observed` collect one
caller-defined observation per validated endpoint, including its objective
interface history and step record. Pressure probes and rejected candidates are
not passed to the observer. An observer error, cancellation or a later failed
step returns no run or observation list. Side effects performed by the caller's
observer cannot be rolled back; the step limit bounds observation count, not
the size or cost of an observation.

`attempt_continue_objective_observed` supports an owned one-step retry. A
preflight rejection returns the unchanged run without a charge. A failed
attempt after preflight, including an observer error, returns the unchanged
physical endpoint and reserves worst-case ordinary and mortar work. A successful
attempt returns the run and its observation. The unobserved APIs retain their
existing return types and behavior.

The `objective_active_cycle` research fixture couples a small, curved,
nonmatching 3D fluid/solid domain to a synthetic activated chamber, a compliant
compartment and an eight-cell 1D vessel. Its 8 ms activation period and
parameters are deliberately accelerated and are not a physiological heart.
The fixture writes accepted endpoint observations to a separate JSONL file,
followed by a completion or failure marker. A failed batch has no committed
run; the JSONL entries are externally saved observations, not a restart state.

No full activation period was completed in this experiment. With 50 FSI
iterations, an initial relaxation of 0.5 and Aitken relaxation bounded to [0.05, 1], the 8-, 16-, 32-, 64-
and 128-step attempts stopped at the FSI coupling limit after 1, 4, 2, 1 and
1 accepted steps respectively. With initial relaxation 0.1 and the minimum reduced to 0.001, the 32-step
attempt accepted eight steps through 2 ms and then stopped at the coupling
limit; the 64-step attempt stopped after one step, and the 128-step attempt
stopped after one step at the objective correction-gain limit. Earlier fixed
relaxation and an undersized-work-budget attempt are retained in the validation
record. These results do not identify the failure's cause or establish a general
stability boundary.

An independent audit of the eight retained 32-step endpoints reconstructed
chamber and vascular pressures, 3D momentum, solid dynamics, port flux and
swept-volume exchange, and the combined volume ledger. The largest reconstructed
momentum discrepancy was about 1.21e-22 N and the largest combined volume error
about 8.28e-25 m³. The audit does not independently integrate the 1D network or
prove convergence. The [validation record](../../validation/objective-observed-v1/run.json)
contains the runs, source snapshots and audit. Anatomical, full-cycle and
clinical validation remain open.

For fixed-point and tentative pressure-probe tracing of the failing ninth step,
see [objective FSI diagnostics](objective-fsi-diagnostic.md).

A later [tolerance and time-step experiment](objective-cycle-tolerance.md)
completed synthetic periods under explicitly looser transfer bounds and records
the remaining work and convergence limitations.
