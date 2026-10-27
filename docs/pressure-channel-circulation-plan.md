# Synthetic pressure-channel, circuit and 1D circulation experiment

Freeze this plan before implementation. Add an opt-in CPU research transaction
joining the existing aligned D3Q19 channel to two vascular compartments in the
existing closed 0D/1D `Circulation`. Each channel endpoint connects to a distinct
compartment. Require identical density throughout the 1D network and channel,
finite synchronized clocks, matching initial pressure planes, positive volumes,
and an already closed circulation. Do not expose this as clinical/API behavior.

For each lattice step, trial the channel at the starting compartment pressures,
accept its normal channel checks, and use its two signed outward mass transfers
divided by reference density and lattice duration as constant volume-rate
sources into the corresponding compartments at both 1D/0D Heun stages. Advance
cloned network and circuit with their existing CFL and stage-flux handling;
then trial the same channel start at the resulting end compartment pressures.
Require the final channel transfers to match the probe and the end boundary
pressures to match the circuit. Account for channel interior mass, 1D vessel
volume and all circuit compartment volumes; after subtracting numerical
collision change, require the declared closed-system relative mass limit. Reject
any failure atomically, including cancellation and exhausted shared network
work. Persist the existing cumulative absolute collision-source ledger across
split trials. Both probes remain explicit one-step staggered approximations;
there is no claim of strong coupling, port energy conservation or physiological
accuracy. Preserve prior failures and do not use patient data.

Tests must cover equilibrium, nonzero/reversed transfer, both network segment
orientations, shared-stage 1D/0D conservation, signed exchange, initial pressure
and density mismatch, invalid duplicate compartment binding, cancellation,
resource exhaustion, numerical rejection, split versus whole exact replay,
and staged-state restrictions. Check full channel/circulation/clock rollback.
Compare a zero 3D-source 1D/circuit stage integration with the existing
`Circulation` advance; test total source-volume bookkeeping independently.

Synthetic numerical study: use the frozen reversed-flow 12³/123 initial channel
and 0.12 s duration, asymmetric reservoirs and corrected collision mode from the
prior holdout. Add one 1D vessel connected between those same two compartments:
16 equal cells, length 0.01 m, reference area 9e-6 m², reference pressure 0.3 Pa,
stiffness 100 Pa, density 1060 kg/m³ and viscosity 0.004 Pa s. Use 1e6 Pa s/m³
resistance in both directions at both vessel ports and 5e6 Pa s/m³ resistance
in both directions for the direct 0D connection. Initialize vessel at reference
area and zero flow. Run full channel duration with maximum circuit/1D step
0.001, 0.0005, 0.00025 and 0.000125 s, at fixed channel lattice timestep. The
finest is an internal time-resolution reference, not an independent physical
solution. At four frozen phases record compartment pressures, both channel link
flows, 1D port flows, vessel and circuit storage, collision sources and mass.
For pressures normalized by 0.462 Pa and channel/1D flows by 1e-7 m³/s, require
the maximum phase difference between 0.00025 and 0.000125 cases <=0.02, and
no greater than the maximum difference between 0.0005 and 0.00025 cases.
Require every step: positive volumes; Mach <=0.15; channel mass residual <=1e-8
of channel mass; pressure roundtrip <=1e-5 Pa; probe transfer mismatch <=1e-13
kg; global mass residual <=1e-9 of total mass; cumulative absolute per-step
aggregate collision source <=1e-8 of initial channel mass. Require pressure and
flow feedback to change relative to the frozen channel-only case at the final
phase by at least `1e-8 Pa` for either compartment pressure and `1e-12 m³/s`
for either channel port; report signs and units without claiming a physiological
response.

Preserve exact source, executable, inputs, full histories, resource results and
all failed cases. Independently audit stored field mass, signed transfers,
reservoir pressure laws, all conservation ledgers, source budget, comparison
and refinement gates. Verify source-bound CPU tests and strict Clippy on Rust
1.88 and 1.99. Per-process limits are 120 s and 2 GiB RSS, overall 1800 s and
1 GiB output. Do not alter thresholds after observing the results. GPU, broader
geometry, strong coupling, real anatomy and the original Beltrami failure remain
outside this study.
