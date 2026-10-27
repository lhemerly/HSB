# Explicit chamber-elastance intervention: native comparison

Extend the native 0D circuit API with a distinct, immutable candidate action
that scales the minimum and maximum elastance of a specified chamber. Apply
both caller-supplied finite positive multipliers to that scenario's own
baseline chamber, preserve its activation timing, unstressed volume, initial
volumes, other compartments, connection order and all baseline models. Reject
invalid indices, vascular compartments, nonpositive/nonfinite multipliers,
overflow, underflow and inverted elastance bounds. These are hypothetical model
parameter changes, not repairs, tissue mechanics or clinical interventions.

Add a separate typed native request/report carrying either the existing
connection restriction or the new chamber change. Share the original solver,
comparison budgets, numerical gates, directional transfer accounting, ordered
connection indexing, failure isolation and suppression of differences on failed
or rejected runs. Keep the existing public request/response types and behavior
unchanged. Retain each new request in its report so exact actions and scenario
inputs remain visible.

Before claiming behavior, test multiple distinct scenario chamber parameters,
independently construct the scaled circuit without the transformation helper,
and compare its full saved trajectory and sampled pressures against the new
candidate. Check connection-restriction parity against the existing API,
including a closed-edge directional case, invalid-action isolation and no
baseline mutation. Verify invalid scaling, overflow, underflow, inverted bounds,
wrong compartment type, invalid index, and rejection behavior. A numerical
pass is not patient calibration, clinical validation, FSI or proof of benefit.
The initial delivery is a native API; do not silently extend the existing
synthetic manifest, HTTP or MCP schema without an explicit matching contract.

Regression check for the shared comparison refactor: run the same archived
synthetic low-scenario manifest through the prior and updated executables, for
net and directional transfer modes. Keep the case, candidate, initial volumes,
500 cycles, tolerances and 250,000-attempt cap fixed. Require passing numerical
outcomes and compare the complete old and new report JSON structures and every
numeric field; require exact equality even though the archived release and updated debug builds differ.
If equality fails, retain the discrepancy rather than weakening the criterion.
This reuses an observed synthetic fixture and does not establish independence
or clinical validity.
