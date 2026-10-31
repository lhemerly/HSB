# Closed-circuit inertial-flow model and external control

The svZeroDSolver `BloodVessel` element places its resistance before its
compliance and its inertance after the compliant node. A plain series RL edge
matches that element only when vessel compliance and stenosis are zero; it
must not be treated as a drop-in model of the full published four-chamber
vessels. Adding an inertial flow state is nevertheless necessary for that case.

Add a separate native closed circuit that reuses Heart compartment pressure
laws and supports both its algebraic resistive connections and inertial
edges. Each inertial edge satisfies `L dQ/dt = P_from - P_to - R Q`, and
each edge removes and adds exactly the same flow from its adjacent volumes.
Use positive SI resistance and inertance, explicit initial flows, bounded graph
sizes and work, and a declared positive time scale converting flow state to
volume-equivalent units for the existing adaptive integrator. Preserve the
existing circuit's API and do not claim 0D/1D, FSI, checkpoint, service or
clinical integration for this new model. Validate graph indices and
connectivity and reject invalid initial states or nonfinite numerical output.

First check a two-equal-compliance circuit against its damped analytic
solution and energy dissipation, including flow reversal and volume balance.
Then, before observing the new numerical comparison, use the previous
asymmetric synthetic two-chamber fixture, replacing its A-to-B valve by a
zero-compliance, zero-stenosis svZeroDSolver BloodVessel with R=0.5 and
L=0.2; keep the B-to-A piecewise valve. Give both solvers the same volumes,
flows and pressures. Run the pinned v3.2 solver with `rho_infty=0` at 1600,
3200, 6400 and 12800 intervals per 1-second cycle over three cycles. Compare
all six volume, pressure and flow outputs with independently coded reduced
two-state RK4 references at 128000 and 256000 steps per cycle. Require
reference agreement below `1e-8`, Heart error below `2e-7` at every grid,
and finest external error below `1e-4`; require conservation and external
connection continuity below `1e-8`. Preserve any failed result. These are
synthetic numerical checks, not patient-specific or clinical validation.

## Observed result

The analytic damped-flow test passed, including exact volume balance,
flow reversal and the analytic energy-dissipation identity. The synthetic
two-chamber external comparison passed every predeclared check. The refined
references differed by at most `4.26e-11`. Heart's maximum difference from
the finer reference over the four grids was `4.65e-10`; svZeroDSolver's
maximum difference decreased from `4.69e-4` at 1600 intervals to `5.85e-5`
at 12800. These are source numerical units and characterize this control,
not physiological or clinical accuracy. The [receipt](evidence/inertial-circuit-control.json)
records the per-grid metrics and artifact hashes.

The native `InertialCircuit` is an experimental 0D-only API with pressure-law
compartments, algebraic resistors and dynamic series R-L edges. Its explicit
flow-state scaling controls the adaptive error norm. Only output-time volume
positivity is checked; intermediate positivity is not guaranteed. It does
subsequently gained [resistive star junctions](inertial-junction-plan.md), but
does not yet support arbitrary junction networks, compliant vessel elements,
inertial valves, 0D/1D or FSI coupling, service access or restart checkpoints.
The receipt hashes describe the earlier source before this later API extension.

To reproduce with the pinned v3.2 CPython 3.14 module, from the repository
root and using a new output path:

```sh
cargo test -p hemo-solver-0d --test inertial_circuit --locked
cargo build --release -p hemo-solver-0d --example svzerod_inertial_chamber --locked
python3 scripts/compare_svzerod_inertial.py /path/to/svzerod.cpython-314-x86_64-linux-gnu.so target/release/examples/svzerod_inertial_chamber /tmp/heart-inertial-comparison.json
```

The comparator pins the module and starting fixture hashes and uses an
endpoint-stage external method. The independently distributed module was not
rebuilt from source. Reproducing the full published four-chamber case still
requires matching compliant vessel placement and the case's exact junctions,
initial state, topology and time refinement, among other checks.
