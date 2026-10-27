# Version-2 synthetic action manifest and analysis

Provide a strict version-2 synthetic manifest whose tagged actions explicitly
specify either an existing connection restriction or a chamber-elastance scaling.
Keep the version-1 schema and normalized JSON unchanged. Reuse the native
action comparator, service work/input/output limits, numerical statuses,
directional transfers and failure isolation. Support local bundle run, checksum
verification, same-executable replay and sensitivity analysis, plus separate
stateless authenticated HTTP and MCP action comparison/sensitivity interfaces.

For pressure-volume work, reconstruct each candidate's own chamber law after
its action; the baseline retains its original law. A failed or rejected run has
no result and cannot supply an overall classification. Validate selections
before starting a service solve. Validate both versioned request and response
schemas; test unknown fields, invalid indices/actions, work budgets, output
limits, authentication, cancellation, incomplete cases and v1 compatibility.

As a bounded numerical check, take the archived low-scenario synthetic circuit
with its original 500-cycle plan and 250,000-attempt cap. Compare the specified
connection restriction and a separate 10% scale of both LV elastance bounds.
Run a version-2 local bundle and exact same-executable replay; verify both
bundles. Independently calculate final-cycle pressure-volume work from saved
volumes, activation law, original and scaled chamber parameters. Require each
reported work to match the independent trapezoidal result within 1e-10 J, and
require the scaled candidate's correct work to differ from incorrectly using
the baseline pressure law by at least 1e-3 J. The work is model-dependent and
not clinical validation or an intervention ranking. Record inputs, selected
source and executable hashes, diagnostics, logs and all numerical outcomes.
