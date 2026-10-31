# Compact 3D/0D/1D reference comparison

Fix this protocol before running the compact solver. Reuse the previously
audited [wavefront-corrected linear reference](evidence/pressure-channel-circulation-wavefront-reference.json)
and the original [comparison thresholds](pressure-channel-circulation-reference-plan.md)
for the already observed synthetic reversed-flow family: 12³/123 and 24³/492,
984 and 1968 lattice steps over 0.12 s, with the same 16-cell 1D vessel,
circuit, material values, 0.000125 s 1D/circuit maximum step and corrected
collision mode. Generate current analytic initial populations; the archived
initial fields are unavailable, so no exact archival replay is claimed.

Before running compact cases, verify the reference and its saved independent
audit hashes and re-evaluate every saved quarter-phase pressure and 1D port
flow and midpoint channel flow using the separately assembled endpoint-system
inversion. Require maximum normalized discrepancy <=`1e-6` as in the saved
audit. Preserve the earlier failed finite-volume and uncorrected inversion
references, and do not change thresholds if the reference recheck fails.

Require per-case maximum normalized quarter-phase errors <=0.05 for each of
reservoir pressure, channel inlet/outlet flow, and 1D vessel port flow; pressure
uses the case's initial difference and flow uses `1e-7 m³/s`. Require the
24³/492 pressure and channel-flow errors to be below 12³/123, and the 24³
2x→4x final pressure-difference and outlet-flow changes to be <=0.02 and no
larger than the nominal→2x changes. This is joint resolution/timestep
sensitivity and not a pure temporal-order test. Retain the existing `1e-8`
relative absolute collision-source limit, pressure/transfer, solver acceptance
and closed-system mass bounds on every step; preserve all failures.

Save source snapshots, executable, prechecked reference, every step's channel
transfers, compartment pressures and volumes, network port states, source and
mass ledgers, and initial/final populations. Independently recompute metrics,
pressure/port-resistance relationships, reservoir and combined storage ledgers,
and initial/final interior mass from saved populations. Per-process limits are
120 s wall, 2 GiB RSS; retained data is capped at 256 MiB and disk headroom at
least 2 GiB. Preserve incomplete cases and do not report a passing scientific
result unless every fixed gate succeeds. This linearized synthetic reference is
not independent nonlinear, anatomical, GPU, clinical, FSI or strong-coupling
validation. The earlier Beltrami and legacy-collision failures remain open.
