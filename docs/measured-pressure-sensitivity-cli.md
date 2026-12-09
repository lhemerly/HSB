# Pressure measurement sensitivity scenarios

The experimental dynamic solid can replay a pressure waveform with a caller-selected coherent standard-deviation shift. `hemo-sim pressure-sensitivity` compares three completed runs and reports probe displacement differences. These are specified what-if scenarios, **not confidence intervals**, a probability distribution for motion, or clinical predictions.

## Run the synthetic example

Build `hemo-sim` and create the electrical run described in [the electrical instructions](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/electrical-cli.md). The following uses the fabricated pressure CSV and three included configurations; all destinations must be new:

```sh
for scenario in lower nominal upper; do
  ./target/release/hemo-sim electrical-dynamics \
    --mesh examples/electrical/br77-slab-r2.vtu \
    --electrical-run /private/path/electrical-run \
    --pressure-data examples/electrical/synthetic-pressure-measurements.csv \
    --config examples/electrical/br77-pressure-$scenario.json \
    --output /private/path/pressure-$scenario || break
done
./target/release/hemo-sim pressure-sensitivity \
  --lower /private/path/pressure-lower \
  --nominal /private/path/pressure-nominal \
  --upper /private/path/pressure-upper \
  --pressure-data examples/electrical/synthetic-pressure-measurements.csv \
  --output /private/path/pressure-sensitivity
```

The example uses a synthetic slab and fabricated pressures, standard deviations and unit conversions. Its electrical input ends at 0.02 s, and subsequent motion assumes no further activation. Initial pressure is applied to a zero-displacement, zero-velocity solid; it is not a preloaded equilibrium. The load is fixed-direction force per reference area, not pressure normal to a moving chamber. The example is not patient-specific or clinically validated.

## Select scenarios

For a measurement CSV with a positive `stddev` at every source time, `measurement_traction.pressure_sigma_multiplier` selects a finite value from `-3` to `3`. The source sample used by mechanics is `value + multiplier * stddev`, **in source pressure units**, before applying the configured pressure scale and offset. The shifted samples are then interpolated linearly. The same multiplier applies at every source time. Zero is the default and works with or without a `stddev` column; a nonzero multiplier requires it. This coherent shift is a specified experiment, not an assumption that real errors share that correlation.

The report command requires the original CSV, which must match the source hash in all three run receipts and include standard deviations. The lower multiplier must be negative, nominal zero, and upper positive; their magnitudes may differ. All remaining configuration values, mesh and electrical input identities, probe IDs and sample times must match. The command verifies the saved config, probe-trace and load-trace hashes before comparing. Hashes detect mismatches but do not authenticate files. Do not assume that the lower-pressure case has lower displacement at each time or that either run bounds any other result.

The new owner-only output directory contains `probe_scenarios.csv` with all three displacement vectors and their Euclidean differences from nominal at every saved probe and time. `sensitivity.json` records source and run-receipt hashes, multipliers and the maximum difference, time and probe for each scenario. A failed write can leave a partial directory. Input and output can contain sensitive information; this preview is not approved for identifiable patient data.

Only the two selected pressure perturbations are compared. Time-correlation assumptions, patient measurement bias, geometry and registration, material parameters, activation, numerical error and model discrepancy are not quantified. Independent physiological and application-specific clinical validation remain open.

## Evidence

The [synthetic study](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/measured-pressure-sensitivity-plan.md) independently audits each shifted load and solid run, and checks the report against the saved probe traces. Tests cover missing standard deviations, bounds on the multiplier, mismatched source and altered trace. The included study is one numerical example, not a general uncertainty analysis.
