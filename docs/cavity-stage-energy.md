# Stage-integrated cavity/circulation work

The opt-in `trial_with_stage_energy` method records source work, 0D connection
loss, port pressure-drop work, and vessel-side and compartment-side static
pressure work during the same accepted Heun stages used by the 0D/1D volume
advance. These are extra states on each independently cloned pressure-search
candidate. Only the chosen candidate's work appears in its trial report;
committed physical state changes only when that trial is committed. The
existing `trial` method does not request the diagnostic.

For the [predeclared 128-cell synthetic case](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/cavity-stage-energy-plan.md), the
[independent arithmetic audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/cavity-stage-energy-audit.json) finds a
maximum per-step discrepancy of `2.42e-20 J` between reconstructed 0D stored
energy change and stage source/port work less direct resistor loss. The maximum
port-work decomposition discrepancy is `4.65e-27 J`. The results use the 0D
linear pressure–volume laws of this synthetic fixture; they do not establish a
general energy identity for arbitrary active chambers.

Over 0.08 s, the signed source work into the circuit is `-3.472e-9 J`, the
direct circuit resistor loss is `3.112e-9 J`, and the port pressure-drop work
is `2.719e-11 J`. The difference between the integrated circuit-side source
work and the opposite endpoint cavity-side source work is `-2.041e-12 J`.
Those two quantities use different time representations of the partitioned
exchange; this difference is not by itself a complete coupled energy residual.

A one-substep test independently reconstructs the Heun predictor and verifies
source and direct-resistor work. Other tests compare the entire staged physical
trajectory bit-for-bit with ordinary trials and exercise reverse flow,
orientation, equilibrium, discard, cancellation, invalid brackets, model
identity and resource limits. Five earlier fixed-pressure, closed-reservoir,
exchange, vessel-grid and endpoint-energy trajectories were
[replayed bit-for-bit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/cavity-stage-energy-replays.json). The
[check record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/cavity-stage-energy-checks.json) records two-toolchain
regressions, strict Clippy, audit corruption checks and selected source hashes;
the hashes are not a full transitive dependency snapshot. Full stage
trajectories and logs remain in the local ignored `data/cavity-stage-energy-v1`
directory.

The original measurements covered static-pressure work at the 0D/1D interface
and the circuit source. A subsequent [stage kinetic-transport extension](cavity-stage-kinetic.md) adds vessel-port kinetic flux. Distributed viscous
dissipation, numerical energy changes, active chamber work and a full
wall/fluid interface power balance remain unaccounted. The earlier endpoint estimate remains a
sampling-dependent diagnostic, not a complete discrete ledger. General 3D
flow, FSI and clinical acceptance remain open.
