# Synthetic closed-circulation shunt comparison: fixed plan

This plan is fixed before constructing or running the comparison. It asks how
an idealized resistive LV-to-RV shunt changes a closed lumped circulation when
its resistance is increased or the connection is closed. It does not model a
septal opening's jet, patch geometry, tissue, valve mechanics, healing or a
patient, and is not a recommendation for treatment. Do not infer a beneficial
repair from a change in any one output.

Use the existing numerical eight-compartment four-chamber fixture in
`hemo-solver-0d/tests/numerics.rs` (LV, systemic arteries, systemic veins, RA,
RV, pulmonary arteries, pulmonary veins, LA). Keep its eight original links,
parameters, phase, 0.8 s period and initial blood volumes. Add one symmetric
resistor from LV to RV, 0.5 mmHg s/ml, with outward LV-to-RV positive sign.
Compare three explicitly prescribed models: baseline, a fourfold shunt
resistance, and complete shunt closure. Every model starts at the same initial
volumes and independently evolves under unchanged physiological assumptions.
For uncertainty, repeat all three with systemic vascular resistance multiplied
by 0.8, 1.0 and 1.2; the same scenario applies to all candidates. These are
deliberate numerical scenarios, not fitted or validated physiology.

Integrate 500 cycles (400 s), with samples every 0.004 s for the last two
cycles. Use maximum step 0.004 s, relative tolerance 1e-8 and absolute
tolerance 1e-14 m³, with the existing adaptive RK method. Repeat at half the
maximum step and tighter tolerances (1e-9 and 1e-15 m³); compare all last-cycle
volume samples with `1e-11 m³ + 1e-4 * max(|V|)` per compartment. Check
finite positive sampled volumes, relative total-volume drift <= 1e-9, and
cycle-to-cycle state difference <= 0.5% per compartment using a 1 ml denominator
floor. If periodic convergence fails, report the failure and do not present a
settled-cycle comparison as accepted.

Independently reimplement pressure laws, all flows and conservative volume
derivatives in Python, integrating from the **same saved start of the last two
cycles** with fixed-step classical RK4 at 0.0005 s and 0.00025 s. Compare
reference refinements and Rust samples for both cycles using the same volume
tolerance; this checks the terminal interval, not independent equilibration
from the initial condition. Independently recompute pressure, instantaneous
flows and trapezoidal last-cycle means. Report systemic and pulmonary mean
flows, net signed shunt flow, pulmonary/systemic ratio, LV/RV pressure ranges,
cycle convergence, mass error and the difference between candidate and
baseline within each scenario. Record all failures and avoid ranking if any
required gate fails. Finite reverse-valve resistance and pressure laws are
those of the fixture; shunt pressure-flow behavior is strictly linear.

Record sources, configuration, exact binary and hashes, wall time, peak RSS,
integrator accepted/rejected steps, raw trajectories, reference results, and
failed runs. Require <=120 s per process, <=2 GiB peak RSS, <=1800 s total,
and <=1 GiB output. Run without patient data, uploads or publication. This is
an idealized software/numerical comparison; independent physiological and
clinical validation, uncertainty in anatomy, and 3D flow remain absent.
