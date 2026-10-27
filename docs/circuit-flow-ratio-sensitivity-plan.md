# Guarded paired flow-ratio sensitivity

Extend the local scenario-sensitivity analyzer with `mean_connection_flow_ratio`:
last-cycle signed net mean flow of the explicitly selected numerator connection
(`index`) divided by that of `denominator_index`. Both indices refer to the
original baseline graph and use the declared connection orientation. Require a
caller-specified positive finite `minimum_denominator_flow_m3_s`; accept a ratio
only when the denominator is strictly greater than that threshold and the
numerator is nonnegative. Ratios are dimensionless. A caller can identify
pulmonary and systemic connections to calculate Qp/Qs, but the software does
not infer their anatomy or directions. This is ratio of cycle-integrated mean
flows, not the average of instantaneous ratios or gross directional flows.

For each run, distinguish `available`, `run_not_passed`,
`denominator_below_threshold`, `negative_numerator`, and `ratio_nonfinite` or
`ratio_underflow`. An undefined result is null with an explicit status; never
make it a number, silently omit its scenario, or produce a complete envelope.
A failed candidate remains a separate numerical status. Compute paired
candidate-minus-baseline ratio differences only when both are available and
retain existing behavior and JSON structure for all older metric kinds. Validate
indices, required parameters and reject ratio-only parameters on other kinds.
Do not impose a denominator floor or pick connections implicitly.

Use the already observed three-scenario synthetic circuit bundle. Select
pulmonary net flow connection 5 divided by systemic connection 1, oriented in
the nominal positive circulation direction, with a declared floor 1e-8 m³/s.
Independently reconstruct both mean flows from cumulative net transfers at the
last-cycle endpoints for baseline and candidates; account for closed-edge
remapping and compare all six paired values and envelope endpoints to 1e-10.
Record zero, threshold, negative, overflow, underflow, missing/failed-run,
malformed-selection and output immutability tests. Replay the existing net-only
and directional-only sensitivity selections unchanged except executable hash.
Run Rust 1.88 and default tests and strict Clippy and a workspace check. The
replay is synthetic and previously observed; it is not clinical validation or a
new physiological holdout. Record selected hashes, resource use and failures.
