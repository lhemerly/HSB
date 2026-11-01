# Supply a 1D inlet waveform

`hemo-sim prepare-1d-inlet` replaces the single prescribed `FLOW` inlet table in a supported svOneDSolver case with a caller-supplied waveform. This enables a measured flow trace to be used as a boundary-condition input; it does not establish that the measurement belongs to the anatomy, is correctly timed or is physiologically suitable. The workflow is for research, not patient care or clinical decisions.

The data file is UTF-8 CSV with exactly `time,value` as the header and two finite numbers per row. The configuration explicitly defines:

```text
case time = data time × time_case_units_per_data_unit + time_offset_case_units
case flow = data value × flow_case_units_per_data_unit + flow_offset_case_units
```

Time scale must be positive and flow scale nonzero. Transformed times must start exactly at zero, increase strictly and end at a positive period. There must be at least two points. All input and converted values must be finite. `periodicity` must explicitly be `repeat`: the pinned svOneDSolver linearly interpolates between table points and repeats the waveform with a period equal to the final time. The first and last converted flow values must differ by no more than the caller-supplied nonnegative `endpoint_tolerance_case_units`. A nonzero permitted mismatch remains a discontinuity at the cycle boundary. The tool does not smooth, resample, reconcile endpoints or estimate uncertainty. Its CSV does not accept an uncertainty column.

The supplied source case must use a single `SOLVEROPTIONS` inlet with `FLOW` and an inline `DATATABLE ... LIST`, and that table must not also be referenced as a segment boundary condition. Duplicate table names are rejected. The tool replaces only that table's values, strips original comments from the prepared case to avoid stale claims, and retains the original case separately. Geometry, material, initial state, solver settings and outlet conditions remain as supplied; they are not validated. In particular, the solver's initial output is the case's initial state and may differ from the waveform's first value.

Unit labels, conversion factors, sign convention, sample location, acquisition phase and provenance are caller assertions; the program cannot verify them. The config fields `data_time_unit`, `data_flow_unit`, `case_time_unit`, `case_flow_unit` and `provenance` record those assertions. The new directory contains `source.in`, `waveform.csv`, `config.json`, `case.in` and `inlet-preparation.json`, including input and output hashes and the endpoint mismatch. Hashes identify bytes but do not authenticate sources. Data and case files may contain identifiable or sensitive information; Unix outputs are owner-only but are not de-identified, and this preview is not an approved identifiable-patient-data workflow.

## Synthetic example

The included waveform is invented. Its time is in milliseconds and its flow in mL/s; the config asserts conversion to seconds and cm³/s for the cgs bifurcation example. The original solver input has an initial inlet flow of zero, while the synthetic waveform starts at 10 mL/s. Paths must be new.

```sh
cargo build --release -p hemo-sim --locked
./target/release/hemo-sim prepare-1d-inlet \
  --case examples/svoned/bifurcation_RCR.in --data examples/svoned/synthetic-inlet.csv \
  --config examples/svoned/synthetic-inlet-config.json --output /private/path/inlet-case
./target/release/hemo-sim run-1d --solver /path/to/OneDSolver \
  --case /private/path/inlet-case/case.in --output /private/path/inlet-run \
  --units unverified --provenance 'synthetic bifurcation and synthetic inlet'
./target/release/hemo-sim compare-1d-data --run /private/path/inlet-run \
  --data examples/svoned/synthetic-inlet.csv --segment seg0 --node 0 --field flow \
  --output /private/path/inlet-comparison --time-axis input-grid \
  --time-scale 1000 --time-offset 0 --value-scale 1 --value-offset 0 \
  --time-unit milliseconds --value-unit mL_per_s --role calibration \
  --provenance 'same synthetic waveform used as inlet; not independent data'
python3 scripts/audit_svoned_inlet_demo.py /private/path/inlet-case /private/path/inlet-run /private/path/inlet-comparison
```

The comparison intentionally labels the waveform `calibration`: it is the same data used to drive the model. The first comparison residual is `-10 mL/s` because the case's initial output is zero. At other observation times, comparing via the coarser saved output introduces interpolation differences. This is not independent validation.

## Evidence and limits

On the pinned unmodified native solver, the synthetic case completed 2,000 steps without logged errors or warnings. An independent audit confirmed that the transformed table matches all five input samples, all other case cards are unchanged, and 200 positive-time inlet outputs match the repeated piecewise-linear waveform within `2.1e-12 cm³/s`. The initial state was separately checked and is not required to equal the inlet at time zero. The [evidence record](evidence/svoned-inlet.json) records hashes and the observation comparison. These checks verify a synthetic boundary-data path, not blood-flow accuracy, measurement quality or a clinical application.

Real patient use requires verified measurement units and timing, correct geometry and location, data quality and uncertainty assessment, a suitable initial state and outlet parameters, a secure data lifecycle, independent validation and application-specific clinical assessment. Only one periodic inlet table is supported; pressure boundaries, multiple independent inlets, irregular or non-repeating waveforms and uncertainty propagation remain open.
