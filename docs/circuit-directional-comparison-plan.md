# Directional transfers in prescribed circuit comparisons

Fix this plan before implementation. Extend the existing synthetic comparison
with an opt-in directional mode; the default request and output remain the
existing net-transfer behavior. Run each scenario and candidate from its
existing independent initial state using the separately verified directional
solver when opted in. A run's reported net is forward minus reverse, and all
existing positivity, periodicity, volume and node-balance gates still apply.
Also reject a directional run if any gross forward or reverse interval transfer
is negative beyond that interval's existing absolute-plus-relative node-balance
tolerance. Do not clamp values. This is a numerical check, not physiological
validation.

Retain raw gross cumulative traces in candidate graph order, like the existing
net traces. Summarize the last full cycle's forward and reverse mean flow in the
original baseline connection order, inserting zeros for a closed connection.
Candidate-minus-baseline directional differences are returned only if both runs
pass. Record rejected traces as before; isolate failures per candidate. Values
are SI and directional means are magnitudes, with any tolerated numerical
roundoff retained.

Expose the same optional synthetic manifest flag to local replay, HTTP and MCP.
Omitting it or setting false preserves existing response fields and normalized
serialization of old manifests. Do not imply the service stores cases or accepts
patient data. Extend trace-size and work-budget accounting to include extra
gross states and retained arrays, using saturating arithmetic before allocation.
Retain all current limits, reject over-budget requests, and keep the response
size cap. The optional response fields and schemas must match actual output.

Verify analytical one-way and bidirectional cases, closed-edge index mapping,
zero and nonzero directional flow, node/edge balance, rejected candidates and
differences, normalized-manifest compatibility, admission and response limits,
and actual HTTP and MCP parity. Re-run the archived nine-case synthetic shunt
fixture with its fixed 250,000-attempt per-run budget and unchanged numerical
limits; retain any per-run work-budget or numerical failures. Compare net
volumes and cycle means against the archived net-only results within
1e-9 m³ and 1e-9 m³/s, respectively; independently reconstruct the directional
cycle means and node balances from raw trace. A replay of the same observed
synthetic cases is not independent physiological validation.

Bound individual test processes to 120 s and 2 GiB RSS, release campaign to
1800 s and 1 GiB, and keep all data local. Do not mark an invalid candidate or
an over-budget run as successful or relax the fixed numerical criteria after
seeing outcomes. This work does not resolve the separate 3D failure.
