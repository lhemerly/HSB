# Compare a 1D result with observations

`hemo-sim compare-1d-data` compares a supplied time series with pressure, flow or area at one explicitly selected svOneDSolver segment and zero-based node. It interpolates the simulated values at observation times and reports paired values, residuals, bias, mean absolute error, RMSE and maximum error. Optional observation standard deviations also produce standardized residuals and RMSE. This is a research comparison, not calibration, proof of independent validation or a clinical decision tool.

## Timing and units must be supplied

The solver's raw text output contains **no timestamps**. For the pinned svOneDSolver implementation, the initial column precedes columns saved at the input's specified interval. To use that convention, the caller must explicitly pass `--time-axis input-grid`. The command assumes the time of saved column `i` is `i × input_step_size × input_save_stride`, starting at zero. It checks the solver log has the expected number of strictly increasing printed steps, matching the input time grid within a tolerance for printed precision, and contains `Completed!`; it rejects `Error:`, `Warning:` and `not converg` messages. These checks do not verify physical acquisition time, correspondence to a patient's waveform, all possible warning formats or solver convergence. Other solver versions may not follow the assumed convention.

The mandatory transforms are:

- observation time = inferred solver time × `--time-scale` + `--time-offset`;
- observation value = solver value × `--value-scale` + `--value-offset`.

Time scale must be positive; value scale must be nonzero. The caller must verify time origin, units, signal direction, chosen segment and node, spatial registration and acquisition phase. Unit labels, dataset role and provenance are recorded assertions. Choosing `validation` does not establish that measurements are independent of model construction or calibration. No extrapolation or cycle wrapping is performed. The selected time grid must be finite and strictly increasing, and every observation must lie within it.

The CSV must have exactly `time,value` or `time,value,stddev` as its header. Times must be strictly increasing and values finite. If present, standard deviations must be finite and positive. Use only a run produced by the current runner: it records the solver-log hash, which older preview runs lack. The comparator verifies the source, normalized output and log against the receipt, then rechecks the selected values and log. Hashes detect changes relative to the receipt but do not authenticate the files or bind a genuine solver to them. The output directory must not exist; on Unix it and its copied observation file and JSON report are owner-only. Data, metadata and hashes may be sensitive; no de-identification is performed and this is not an approved identifiable-patient-data workflow.

## Synthetic example

The following generates observations from the **same prescribed inlet waveform** as the upstream bifurcation case. The observations are halfway between saved solver states and use an arbitrary standard deviation of `1 cm³/s`. This tests interpolation and reporting; the observations are not independent measurements.

```sh
cargo build --release -p hemo-sim --locked
./target/release/hemo-sim run-1d --solver /path/to/OneDSolver \
  --case examples/svoned/bifurcation_RCR.in --output /private/path/bifurcation-run \
  --units unverified --provenance 'synthetic bifurcation example'
python3 scripts/make_svoned_inlet_observations.py examples/svoned/bifurcation_RCR.in /private/path/observations.csv
./target/release/hemo-sim compare-1d-data --run /private/path/bifurcation-run \
  --data /private/path/observations.csv --segment seg0 --node 0 --field flow \
  --output /private/path/comparison --time-axis input-grid \
  --time-scale 1 --time-offset 0 --value-scale 1 --value-offset 0 \
  --time-unit seconds --value-unit cm3_per_s --role unspecified \
  --provenance 'synthetic waveform from the same input; not independent data'
python3 scripts/audit_svoned_observation_demo.py examples/svoned/bifurcation_RCR.in /private/path/bifurcation-run /private/path/comparison
```

The included case declares cgs units; the command does not verify that assertion. On the pinned native solver, the example produced 99 pairs and an RMSE of about `0.0863 cm³/s`. An independent arithmetic audit checked every pair against the solver's raw inlet-flow file and reconstructed the observations from the input waveform; its largest arithmetic difference was below `5e-14`. The residual primarily reflects comparing the original waveform with interpolation between saved points. It is not evidence of independent physiological or clinical accuracy.

For real measurements, retain a reviewed source, consent and secure data handling outside this preview, and establish independent measurement locations, units, timing, uncertainty and validation criteria. Patient-specific parameter estimation, uncertainty propagation, real-data validation and application-specific clinical assessment remain open.
