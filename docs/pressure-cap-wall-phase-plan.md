# Aligned pressure-channel cap and wall phase isolation

Use the same aligned N=16 channel fixture, pressure law, fluid parameters,
duration, nominal bounds and 363/726/1452-step schedules as the previous
shifted aligned pressure control. Independently vary the coordinate phases
`phase_x` in `{0, +0.17}` and `phase_y` in `{0, -0.23}` grid spacings, for
four combinations on CPU and hardware Vulkan. The former changes the
physical cap crossings and pressures; the latter changes the physical wall
position relative to the sampled halfway bounceback wall. The corner-node
classification can change when either phase changes, so this is a controlled
geometry experiment, not an isolated algebraic switch. The `+0.17/-0.23`
combination must reconstruct the previous frozen shifted input and outputs
within the prior parity bounds. Do not alter the earlier failed gate.

Before observing results, require every run's central velocity error <=5%,
pressure error <=10%, both final port-flow errors <=10%, transverse velocity
<=1% of the analytic velocity norm, Mach <=0.15 and relative mass-ledger
residual <=1e-8. For each phase/backend require successive central velocity
differences <=2% of the analytic norm, with the latter no larger than the
former. Require CPU/Vulkan population <=2e-7, velocity <=1e-4 m/s, pressure
<=0.001 Pa and per-step ledger <=1e-11 kg. Report all failures. Use the
unsteady planar Poiseuille series evaluated at each case's own physical wall
phase; model the axial pressure as `100*(L/2-x)` with each case's own cap
coordinates. Time-step changes also change relaxation.

Independently reconstruct the masks, candidate labels and nodes, true and
effective cap fractions, lattice topology, initial populations, fractional
f64 first step, selected transfer ledger, final fields and references. Verify
the earlier aligned and matched-wall archive hashes. Report any mask/node
differences before interpreting phase effects, and compare same-case numerical
fields only where the relevant topology matches. Save raw outputs, source
snapshots, exact binary, hashes, gate failures and resources. Limit each
process to 180 s and 2 GiB RSS, GPU buffers to 128 MiB with at least 1 GiB
headroom, files to 100 MiB, total output to 1 GiB, campaign to 1800 s; stop
before starting another run if filesystem free space falls below 128 MiB.
No anatomical or clinical result follows.
