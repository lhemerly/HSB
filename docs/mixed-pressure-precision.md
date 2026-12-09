# Mixed-flow pressure sensitivity and evolution precision

The [fixed diagnostic plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/mixed-pressure-precision-plan.md) asks whether the
corrected initialization's failed time-sensitivity trend persists in f64.
It evolves the exact six archived N=24 f32 initial-population arrays with a
separate f64 stream-and-collision implementation. Rounded f32 lattice weights
and relaxation rates are widened to f64, matching the previous lattice
parameters. The original centered CPU and Vulkan results remain unchanged.

| Initialization | f64 pressure difference, nominal to 2× steps | f64 pressure difference, 2× to 4× steps | Largest f64-to-CPU pressure difference |
| --- | ---: | ---: | ---: |
| Equilibrium | 2.343% | 1.560% | 0.107% |
| Continuity-corrected | 1.099% | 1.415% | 0.100% |

All differences are relative to the independent incompressible reference
pressure norm. The increase therefore persists in f64, and f64 and centered
CPU results meet the plan's 0.5% agreement condition. This supports the
conclusion that f32 evolution alone does not account for the observed trend;
it does not identify the remaining cause. The f64 and centered implementations
also differ in population representation and operation order. The timestep
change alters relaxation and Mach number, so the result is not a pure temporal
order measurement.

The [results](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/mixed-pressure-precision.json) retain all twelve runs,
fields, comparisons and resource measurements. Independent array operations
reproduce the f64 one-step update within 2.09e-17 absolute population units.
The [audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/mixed-pressure-precision-audit.json) separately computes
the updates, moments and pressure trends, and checks archived data and binary
hashes. Its independently reconstructed gauge-free pressures differ from those
derived from the saved density fields by at most 5.04e-10 of the reference
pressure norm. The first audit attempt compared those differently rounded
pressure reconstructions with an overly tight 1e-12 equality tolerance and
failed; the revised audit checks the reconstructions separately and calculates
reported metrics from the saved fields. Both audit records remain local.

The corrected initializer's original mixed-flow pressure gate remains failed,
as does the frozen Beltrami pressure-refinement gate. This diagnostic does not
validate general flow, patient-specific results, or clinical use. The next
investigation should distinguish initialization-driven acoustic transients from
other changes in the discretization as relaxation and timestep vary.

A subsequent [discrete-response diagnostic](mixed-discrete-acoustics.md)
predicts the archived initialization-induced pressure difference at all three
step counts, and its contribution to the observed timestep-change trend, within
the fixed diagnostic tolerances. It does not explain the full control error or
alter either failed gate.
