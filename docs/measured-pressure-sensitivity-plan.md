# Synthetic pressure-scenario sensitivity

Use the same [fabricated pressure waveform](../examples/electrical/synthetic-pressure-measurements.csv), active slab, time grid, units and material as the [measurement workflow](measured-pressure-mechanics-plan.md). Before inspecting the new outputs, run three explicitly prescribed input scenarios: nominal source values, source values minus one reported standard deviation at every source time, and source values plus one reported standard deviation at every source time. The deviation is applied in source pressure units before the declared pressure scale and offset. Each sign is a coherent shift of the entire waveform, not a claim that measurement errors are correlated, normally distributed, or bounded by one standard deviation.

Require the original file hash, geometry, electrical source, transforms and all solver settings to agree across the three runs. Independently reconstruct each step's shifted pressure, reference traction, nodal force, kinetic/passive energy and active/external work at all 101 saved states, using the existing synthetic audit. Require both perturbed pressure traces to differ from nominal and at least one probe displacement to differ by more than `1e-9 m`. Report the maximum displacement change for each scenario and retain any failure. The output is sensitivity to two chosen perturbations, not a confidence interval, uncertainty propagation for the complete model, or a clinical prediction. Tissue material, boundary conditions, registration and activation uncertainty are not sampled.

## Observed result

All three synthetic scenarios completed. Independent reconstruction passed for every saved state; maximum free-force norms were `2.410e-15`, `2.518e-15`, and `2.825e-15 N` for lower, nominal and upper. Against nominal, maximum probe displacement differences were `2.734508e-7 m` for the lower-pressure scenario and `2.734234e-7 m` for the upper-pressure scenario, both at step 51 and probe 612. The independent [report auditor](../scripts/audit_pressure_sensitivity.py) rechecked the three source identities, saved probe data, reported differences and maxima. The nominal trace and diagnostics were byte-identical to the earlier unshifted direct-input run. A changed but valid source CSV was rejected by the report; integration tests also reject missing standard deviations, excessive multipliers and altered traces.

These results measure only the response to two chosen coherent waveform shifts on a synthetic solid. They are not confidence intervals or patient predictions. Hashes and the precise checks are retained in the [evidence record](evidence/measured-pressure-sensitivity.json).

## Reproduce

Run the three configurations and report as in [the sensitivity instructions](measured-pressure-sensitivity-cli.md). Independently audit each run with `scripts/audit_electrical_dynamics_energy.py`, passing the original synthetic pressure CSV as the fourth argument, and audit the report:

```sh
python3 scripts/audit_pressure_sensitivity.py examples/electrical/synthetic-pressure-measurements.csv \
  /private/path/pressure-lower /private/path/pressure-nominal /private/path/pressure-upper \
  /private/path/pressure-sensitivity
```

The runner and report command are Rust; the independent energy audit requires Python and NumPy, and the report audit uses the Python standard library.

The independent energy audit requires NumPy with at least a 63-bit `longdouble` mantissa for its extended-precision strain-energy reconstruction. The Rust simulation runner has no NumPy dependency.
