# Asymmetric chamber activation and external control

The published svZeroDSolver four-chamber case uses separate contraction and
relaxation durations. Heart's existing chamber waveform forces those two
durations to be equal, so it cannot reproduce that case's activation curves.
Add an opt-in, bounded piecewise-cosine chamber law with separate positive
durations and a nonnegative cycle start; require the entire activation to fit
within one period. Keep the existing chamber law and its configuration
unchanged. Evaluate the new law everywhere the circuit computes pressure,
energy and activation work; enforce its period and resolve both durations in
coupled time-step limits. Include the new fields in configuration export and
import and in model fingerprints. It does not add vessel inertance.

Before observing the new comparison, use the existing synthetic two-chamber,
two-valve svZeroDSolver fixture and change only chamber A's contraction to
0.12 seconds, relaxation to 0.28 seconds, and `relax_start` to 0.12 seconds.
The total activation remains 0.4 seconds; chamber B stays constant. Use the
pinned v3.2 module, `rho_infty=0`, and 1600, 3200, 6400 and 12800 intervals
per 1-second cycle over three cycles. Compare all six volume, pressure and
valve-flow outputs to an independently coded reduced one-state RK4 reference
at 128000 and 256000 steps per cycle, and compare Heart to the finer reference.
Require reference disagreement below `1e-8`, Heart error below `2e-7`, and
finest external error below `1e-4` for each of the six fields. Require total
volume and external valve flow continuity within `1e-8`. Retain failures;
this is a synthetic control and does not establish the published full-case
match, physiological accuracy or clinical validity.

## Observed result

All declared checks passed. Across the four output grids, the maximum Heart
error over the six fields was `5.03e-10`; the two independently refined RK4
references differed by at most `7.61e-11`. The external solver's maximum
field errors decreased from `7.48e-4` at 1600 intervals to `8.85e-5` at
12800. All values are source numerical units for this deliberately synthetic
control. Conservation and valve continuity gates passed. The
[receipt](evidence/asymmetric-chamber-control.json) retains per-grid metrics
and hashes. This does not reverse the separately recorded failure of the
earlier default-integrator comparison.

The native `PressureLaw::AsymmetricChamber` takes minimum and maximum
elastance in Pa/m³, period and pulse timings in seconds. The pulse must fit
within one cycle; crossing a cycle boundary is not supported. The configuration
export/import kind is `asymmetric_chamber`. Energy bookkeeping and chamber
scaling include this law, and circulation checkpoint layouts include all its
parameters. These APIs are experimental research tools; a physiological or
clinical interpretation of their inputs requires independent evidence.

To reproduce with the pinned svZeroDSolver v3.2 CPython 3.14 module:

```sh
cargo build --release -p hemo-solver-0d --example svzerod_asymmetric_chamber --locked
python3 scripts/compare_svzerod_asymmetric.py /path/to/svzerod.cpython-314-x86_64-linux-gnu.so target/release/examples/svzerod_asymmetric_chamber /tmp/heart-asymmetric-comparison.json
```

The comparison requires a new output path and refuses a module or fixture
whose hash differs from the pinned values. It uses the external solver's
endpoint-stage control rather than its default time-integration setting.
The independently distributed wheel was not rebuilt from source. A later
[inertial-flow control](inertial-circuit-plan.md) adds an experimental 0D
series R-L edge. The published four-chamber circuit still needs matched
compliant vessels, branched junctions, initial states and topology before a
comparison can be claimed. The historical receipt's plan hash captures this
document before that later update.
