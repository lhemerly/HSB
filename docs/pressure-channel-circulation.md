# Experimental channel, circuit and 1D circulation coupling

The opt-in CPU research path in `pressure_reservoir::circulation` connects the
existing aligned D3Q19 channel to two distinct vascular compartments of the
existing closed 0D/1D circulation. It checks matching densities, clocks and
initial pressure planes. The [frozen plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/pressure-channel-circulation-plan.md)
specifies its synthetic scope and acceptance limits.

At each lattice step a channel probe supplies signed outward mass transfers.
Their equivalent constant volume rates enter the two circuit compartments at
both synchronized 1D/0D stages. The circuit and network advance on cloned
state; a corrected channel trial applies the resulting endpoint pressures. The
CPU and Vulkan paths reuse the validated probe interior; see [CPU retargeting](pressure-channel-cpu-retarget.md)
and [compact Vulkan retargeting](pressure-channel-vulkan-retarget.md). The
transaction accepts only if the probe and final transfers agree and channel,
circuit and vessel storage satisfy the collision-adjusted mass ledger. It
returns a staged state that must be committed as a whole. Cancellation, invalid
inputs, failed acceptance and caller or configured work-budget exhaustion leave
the original state unchanged. The collision-source ledger persists through
split transactions. Port observations in the results are instantaneous end
states; the network's shared stage fluxes, not those samples, determine its
integrated volume exchange.

Four synthetic reversed-flow runs used the frozen 12³ channel, a 16-cell 1D
vessel and two compliant compartments. With the 3D lattice timestep fixed,
maximum normalized four-phase differences over compartment pressures, channel
flows and 1D port flows were `0.001891` between the 0.0005 s and 0.00025 s
maximum 1D/circuit steps, and `0.000949` between 0.00025 s and 0.000125 s.
Both declared sensitivity checks pass. Pressure is normalized by 0.462 Pa and
flow by `1e-7 m³/s`. This is an internal refinement check using the same
solver, not an independent physical reference or a test of the 3D timestep.

In the finest case, the final reservoir pressures were 0.12885 and 0.50300 Pa,
and the channel inlet and outlet flow rates were approximately `−1.336e-7`
and `−1.338e-7 m³/s` in the channel's left-to-right convention. Adding the
1D vessel **and** the direct circuit resistor changed a final compartment
pressure by up to 0.03315 Pa and a channel flow by up to `8.06e-9 m³/s`
relative to the frozen isolated-reservoir case. This is synthetic feedback,
not a physiological or patient-specific prediction.

The [independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-circulation-audit.json)
reconstructs channel and combined-system mass changes, circuit and vessel
volumes, resistive port equations and source budgets from saved histories and
fields. The largest absolute sum of per-step aggregate collision changes was
`8.43e-10` of initial channel mass; cancellation among cells within a step is
still possible. All four runs took about 0.24–0.25 s each on CPU; the maximum
recorded process RSS was about 23 MiB. The [campaign record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-circulation.json)
contains the source, input and executable hashes, fixed gates and measurements.
The full histories, field files, logs and source snapshots are local in
`data/direct-flow-validation/pressure-channel-circulation-v5`.

Focused tests cover zero-source replay against the existing circulation,
independent source-volume bookkeeping, equilibrium, both flow directions,
segment orientation, split replay, cancellation, staged-state rejection,
collision-source and network work limits, and invalid initial configurations.
During development, a stricter `1e-8 Pa` orientation assertion failed for one
endpoint with a `5.06e-8 Pa` difference. The subsequent regression uses the
existing 1D pressure-solver tolerance of `1e-6 Pa`; the stricter failure and
other development corrections are recorded in the
[development record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-circulation-development.json).
The fixed scientific campaign gates were not changed. Network and coupling tests,
hardware Vulkan regression tests for the existing reservoir path, and strict
Clippy passed on Rust 1.88 and 1.99. The workspace and formatting checks passed
on Rust 1.99; see the [build record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-circulation-build.json).

This is a one-step staggered approximation, not a converged implicit interface
or energy-conserving FSI. The later
[joint checkpoint](pressure-channel-circulation-checkpoint.md) can restore this
state when supplied an exact matching model template. The older
channel-only checkpoint is insufficient, and constructing a fresh joint state
still begins a new collision-accounting window.

The study does not validate arbitrary anatomy, 3D timestep refinement, GPU
execution of this new path or clinical behavior. The original Beltrami and
legacy coupling failures remain unresolved.
A later, separately planned [hardware Vulkan follow-up](pressure-channel-circulation-vulkan.md)
checks this same synthetic path; the broader limitations above remain.
