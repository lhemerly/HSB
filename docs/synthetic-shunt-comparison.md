# Synthetic closed-loop shunt comparison

This is an idealized, numerically checked example of the lower-cost comparison
path in the cardiac vision. The eight-compartment model uses the existing
four-chamber numerical fixture, with a symmetric linear LV-to-RV resistor as a
toy shunt. A partial candidate multiplies its resistance by four; a closed
candidate removes it. Each run begins with the same volumes and independently
reaches its own periodic response. The three systemic-resistance scenarios are
applied equally to baseline and candidates. No parameter is patient calibrated.

`ClosedLoop::with_restricted_connection` makes an independent hydraulic graph
candidate and rejects invalid restrictions and closures that disconnect the
graph. It changes both forward and reverse resistances for a partial
restriction. This is not an anatomical patch representation and does not
establish biological, mechanical or clinical benefit.

For the nominal scenario the last-cycle values from the fixed [plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/synthetic-shunt-comparison-plan.md)
are as follows. Flow is signed net flow, in ml/s, and positive shunt flow is
LV to RV. These values are model outputs, not physiological targets.

| Model | Systemic mean | Pulmonary mean | Shunt mean | Pulmonary/systemic ratio |
| --- | ---: | ---: | ---: | ---: |
| Baseline | 97.033 | 144.022 | 46.990 | 1.484 |
| Fourfold shunt resistance | 106.119 | 120.259 | 14.140 | 1.133 |
| Closed shunt | 110.272 | 110.272 | 0.000 | 1.000 |

All nine case/scenario combinations met the predeclared sampled positivity,
total-volume, periodicity, solver-refinement and terminal-cycle independent
reference gates. The largest relative volume drift was 2.29e-13; the largest
cycle-to-cycle volume difference was 6.84e-8 of the per-compartment scale.
The Python reference reimplements the equations in ml and mmHg and independently
integrates the **last two cycles from a saved solver state**; it does not
independently reproduce the preceding 498-cycle equilibration. The largest
reference discrepancy used 1.37% of the permitted volume tolerance. Pressure
and flow were independently reconstructed from the saved states. See the
[campaign record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/synthetic-shunt-comparison.json) and
[archive audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/synthetic-shunt-audit.json).

The post-hoc flow-balance audit also exposed sampling sensitivity at rapid valve
switches. With 4 ms trapezoidal samples, the maximum apparent node-balance
residual was 0.254 ml over a cycle; an independently integrated reference at
0.25 ms reduced it to 0.00126 ml. This finer calculation was not a predeclared
acceptance gate. Its maximum change in the reported systemic, pulmonary and
shunt mean flows across these cases was approximately 0.00022 ml/s. See the
[quadrature sensitivity record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/synthetic-shunt-quadrature.json).
Accurate instantaneous valve flows or pressure-work estimates require their own
sampling and integration checks.

The subsequent [integrated-transfer implementation](circuit-integrated-transfers.md)
addresses the sampled-flow bookkeeping limitation by integrating net connection
transfers at solver stages. It preserves the original results and reports a new
independently checked comparison rather than replacing the earlier sampling
audit.

On this local machine, the full campaign took 10.77 s; individual solver
processes took at most 0.49 s and peaked at 24,032 KiB RSS. The separate audit
process reported 687,728 KiB peak RSS. The raw local directory includes both
integrator settings, two reference refinements, source snapshots, the exact
binary, logs and hashes. [Build checks](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/synthetic-shunt-build-checks.json)
cover both supported Rust toolchains. No GPU performance claim applies to this
0D CPU experiment.

These checks verify the implementation and a restricted synthetic comparison;
they do not validate a patient, pressure-driven septal jet, spatial flow,
tissue, a device or intervention durability. They do not resolve the separate
3D Beltrami pressure failure. No clinical ranking or treatment conclusion is
supported.
