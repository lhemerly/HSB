# Massless resistive junctions for inertial circuits

The published four-chamber example has a zero-volume pulmonary branch between
the right ventricular valve and two compliant pulmonary vessels. To represent
this topology, extend the experimental inertial circuit with a junction whose
arms connect pressure-bearing compartments through positive, potentially
direction-dependent resistances. At each ODE stage, solve for one junction
pressure such that the signed sum of arm flows is zero. A junction stores no
volume. Reject invalid topology, nonfinite values, nonpositive resistance,
and unresolved conservation; retain explicit limits on junction and arm
counts. Include these links in graph connectivity and expose their pressure
and flows for audit. This is a resistive star, not a general zero-volume DAE
or an arbitrary network of massless junctions.

Allow an explicitly lossless inertial edge as well as a positive-resistance
one. This represents the inductor after a compliant vessel node when no
resistor lies between it and the next pressure-bearing compartment; it does
not remove the resistance preceding the compliant node in svZeroDSolver's
vessel. Keep the existing `new` constructor's no-junction behavior.

Before collecting numerical results, test a three-arm directional-resistance
junction against an independently calculated branch solution and its flow
balance. Verify reversal, junction connectivity, invalid inputs, and total
volume and energy behavior for a lossless L-C circuit. Then compare a
synthetic multi-compartment branch case to svZeroDSolver with the same
piecewise valve, vessel resistances, capacitances and inertances, or preserve
any setup mismatch explicitly. A later exact full-case comparison requires
matching the published steady initialization and all topology, not just this
junction. Results remain research evidence, not clinical validation.

For the external branch control, use three synthetic chambers with initial
volumes 1.2, 1.0 and 1.1, common unstressed volume 0.5, and elastances
`E_A=1+3*activation`, `E_B=E_C=2`. Use the previous asymmetric 0.12/0.28 s
activation over a 1 s period. The A-to-junction arm is a valve with forward
resistance 0.5 and reverse resistance 5; the junction-to-B and junction-to-C
arms have symmetric resistances 1 and 2. Return B-to-A and C-to-A through
lossless inertances 0.2 and 0.3, initially at zero flow. The external model
uses equivalent zero-compliance vessels and zero-volume branch and return
junctions with explicitly matched initial pressures and flows.

Run three cycles at 800, 1600, 3200 and 6400 intervals per cycle using the
pinned external module with `rho_infty=0`. Compare three volumes, three
pressures, three junction arm flows and both inertial flows against an
independently coded four-state RK4 reference at 64000 and 128000 substeps per
cycle; its junction pressure uses direct branch enumeration rather than
Heart's numerical search. Require reference refinement below `1e-8`, Heart
errors below `2e-7` at all grids, finest external errors below `2e-4`, and
total volume and external flow-balance errors below `1e-8`. Retain any failed
gate. These numerical bounds are specific to this synthetic control.

## Observed result

The analytic directional-junction and lossless L-C tests passed. The
three-chamber external comparison passed all declared gates. The two
independent reference grids differed by at most `2.65e-10`. Heart's maximum
field error on the tested grids was `4.26e-10`; the external solver's maximum
error decreased from `0.001055` at 800 intervals to `0.000131` at 6400.
The largest measured external branch or connection flow-balance error was
`6.67e-16`, and the largest total-volume difference was `6.80e-14`. These
are numerical values for the synthetic case, not verified physiological units.
The [receipt](evidence/inertial-junction-control.json) records the per-field
errors and hashes. The prior no-junction inertial comparison was rerun and
produced identical per-grid metrics.

The `InertialEdge` research API now represents a positive resistance as
`Some(resistance)` and a lossless edge as `None`; this changes the earlier
experimental field type. `new_with_junctions` admits bounded resistive stars,
and `junction_states` exposes arm flows and pressure for independent audit.
The interface does not yet model arbitrary networks of massless nodes,
compliant vessel blocks as a single primitive, 0D/1D coupling, or checkpoint
and service access. Only sampled volume positivity is checked.

Reproduce using the pinned svZeroDSolver v3.2 CPython 3.14 module, with a new
output path:

```sh
cargo test -p hemo-solver-0d --test inertial_circuit --locked
python3 scripts/test_compare_svzerod_branch.py
cargo build --release -p hemo-solver-0d --example svzerod_branched_chamber --locked
python3 scripts/compare_svzerod_branch.py /path/to/svzerod.cpython-314-x86_64-linux-gnu.so target/release/examples/svzerod_branched_chamber /tmp/heart-branch-comparison.json
```

The full published four-chamber case also defaults to a separate steady
initialization solve in svZeroDSolver. Matching the final values of the
user-supplied initial-condition fields alone would not match the actual
dynamic starting state. Exact topology, vessel compliance placement and
the resulting initialized state need independent checks before comparison.
The later [startup preflight](svzerod-four-chamber-startup.md) measured a
reported pressure/volume endpoint mismatch that prevents exact direct mapping
under the same chamber laws. A subsequent [matched comparison](svzerod-four-chamber-matched-plan.md)
uses an explicit consistent state with the full four-chamber topology. The
receipt for this junction study records the earlier version of this plan.
