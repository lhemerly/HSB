# Synthetic closed chamber–valve cross-solver comparison

This protocol compares Heart and svZeroDSolver on a small, custom closed
two-chamber circuit. It uses svZeroDSolver's published
`LinearElastanceChamber`, `PiecewiseValve` and `piecewise_cosine` components,
but the circuit and parameter set are new synthetic inputs, not a published
clinical case. It extends the separate [R–RCR check](svzerod-rcr-comparison.md)
to active contraction, volume conservation and pressure-driven valve reversal.

For both chambers, `P = E(t)(V - 0.5)` and the total initial volume is 2.2.
Chamber A starts at volume 1.2, with minimum elastance 1, maximum 4, period 1
and active fraction 0.4. svZeroDSolver's `Emax` is an *increment*, so it is 3,
not 4. Its equal contraction and relaxation durations are each 0.2, giving
the same sine-squared activation as Heart. Chamber B starts at 1.0 and has
constant elastance 2. Two opposed valves connect A and B; A→B uses forward
resistance 0.5 and reverse resistance 5, while B→A uses 1 and 10. Both
implement flow `ΔP/R` with resistance selected by the sign of ΔP; at zero
pressure difference the flow is zero in either branch.

The values are passed numerically to both solvers as SI, but are intentionally
synthetic and not physiologically plausible. The pinned
[input](../crates/hemo-solver-0d/tests/fixtures/svzerod-two-chamber.json)
specifies consistent initial pressures, flows and volumes. Run three cycles
using the v3.2 svZeroDSolver wheel and Heart's adaptive integrator. Compare
both against a separately coded one-state RK4 reference that analytically
eliminates the second volume using conservation. Independently refine that
reference, then compare at 400, 800, 1600 and 3200 output intervals per
cycle, retaining all error and work results. Do not assume equivalent time
integration: the external code uses generalized-alpha and Heart uses adaptive
RK4 with step doubling.

Before collecting the comparison, require the two independently refined
reference trajectories to agree within `1e-8` in every reported quantity at
shared times, Heart to agree with the finer reference within `2e-7`, and the
finest external run to agree within `1e-4`. Verify both pressure-flow
directions occur, total volume remains 2.2, and external inlet/outlet flows
for each valve agree. Report observed refinement even if it is not monotone;
preserve failures and do not relax thresholds after seeing results. These
checks do not validate real valve dynamics, physiological parameters, 3D
coupling or clinical predictions.

One 400-interval svZeroDSolver run was used to check input syntax and inspect
its initial and final values before these thresholds were written. No Heart
trajectory or cross-solver error was inspected before declaring the thresholds.

## Observed comparison

The [recorded comparison](evidence/svzerod-chamber-valve-comparison.json)
**failed** its predeclared external-solver error check. Heart and the reduced
reference passed their checks, as did volume conservation, valve inlet/outlet
flow continuity and the requirement to observe both flow directions. The
maximum external A→B flow errors in source numerical units were:

| Intervals per cycle | External vs refined reference | Heart vs refined reference |
| ---: | ---: | ---: |
| 400 | 0.0135402 | 4.20e-10 |
| 800 | 0.00604597 | 7.84e-10 |
| 1600 | 0.00260837 | 5.48e-10 |
| 3200 | 0.00121859 | 4.57e-10 |

The two reduced references differed by at most `1.90e-10` in any reported
quantity on the shared grid. The finest external run's maximum flow error
exceeds the declared `1e-4` limit, despite decreasing with refinement. The
other reported fields and thresholds are retained in the receipt. This
result is a disagreement in one synthetic test, not proof of general solver
accuracy or a clinical finding. The script exits nonzero after writing the
receipt when a declared check fails.

Run with the locally installed pinned svZeroDSolver v3.2 CPython 3.14 module:

```sh
cargo build --release -p hemo-solver-0d --example svzerod_chamber_valve --locked
python3 scripts/test_compare_svzerod_chamber_valve.py
python3 scripts/compare_svzerod_chamber_valve.py /path/to/svzerod.cpython-314-x86_64-linux-gnu.so \
  target/release/examples/svzerod_chamber_valve /tmp/heart-chamber-valve-result.json
```

The output must not exist; the comparator verifies the module and input hashes.
