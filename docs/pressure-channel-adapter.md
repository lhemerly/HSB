# Reusable aligned pressure-channel CPU component

`hemo_solver_3d::pressure_channel` exposes the previously tested pressure-plane
algorithm as a bounded CPU research component. It uses a fully fluid rectangular
Cartesian grid: prescribed pressure nodes at x=0 and x=(nx−1)h, stationary
halfway walls in y, and periodic z. There is no body force or anatomical mask.
Pressure samples are independent inlet and outlet **gauge pressures in Pa** at
the end of each step. Zero gauge pressure corresponds to the configured
reference density, with `p=(h/dt)²(ρ−ρ_ref)/3`. Prescribed pressures must map to
relative lattice densities between 0.9 and 1.1.

`PressureChannelState::initialize` accepts SI velocities and relative density;
`from_shifted` restores validated centered populations and a physical step
count. Restoration validates the bytes, shape and numerical range, not their
provenance. `fields()` returns density, gauge pressure and SI velocity on every
node. A borrowed committed state can create a bounded `trial_cpu` from an
explicit pressure schedule. The trial contains a separate state and per-step
diagnostics; the caller explicitly commits it using Mach and mass-balance
limits. Dropping or rejecting the trial leaves the original unchanged. Failed
or cancelled work reports completed steps and, where available, a cell. The
cancellation callback must be a thread-safe observation without hidden side
effects. Step times must advance representably; time is not inferred from an
iteration count with a different timestep.

Each exchange records mass through the two **interior/boundary lattice-link
planes**, outward-positive for the interior. Nominal volume rates divide by the
fixed reference density and the timestep; they are not general compressible
volume fluxes. The mass residual is final interior mass minus initial interior
mass, plus outward transfers, minus numerical collision mass change. Commit
checks that residual rather than demanding zero net flux or zero storage.
Pressure power, interface mapping and atomic multi-participant commit are not
implemented.

The [fixed verification plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/pressure-channel-adapter-plan.md) replayed the
archived nonuniform preflight, three steady cases and 20 pulsatile snapshots.
All 24 final population arrays matched their archived CPU outputs bit for bit;
the independent [audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-audit.json) rechecked the
inputs, schedules, SI storage and signed transfer ledgers. The largest relative
mass-balance residual was 1.97e-15. Tests cover unequal boundary pressures,
split-step equivalence, restoration, rejected and cancelled trials, invalid
inputs, and non-advancing floating-point time. The
[campaign](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-adapter.json) and
[build checks](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/pressure-channel-build.json) record source, binary,
outputs and resource use. CPU and GPU-feature tests and focused Clippy passed
on Rust 1.88 and 1.99. A later [reusable Vulkan backend](pressure-channel-vulkan-adapter.md)
implements the same trial contract and was checked against those CPU cases.
One full-duration 32³ pulsatile CPU replay
took 4.81 s and 61,940 KiB peak RSS on this machine.

The reusable component does not establish general pressure-boundary accuracy,
anatomical geometry, circulation coupling, FSI or clinical validity. In
particular, the original Beltrami pressure-refinement failure remains failed.
Raw artifacts are local in `data/direct-flow-validation/pressure-channel-adapter-v2`,
after the earlier private GitHub checkpoint.
