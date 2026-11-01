# Fit one 0D parameter to observations

`hemo-sim fit-0d` runs a **trusted, separately supplied svZeroDSolver executable** for each value in a caller-specified finite grid, compares one output field with a local observation CSV, and records every candidate and its score. The runner is Rust; Python is not required for fitting. This is an experimental research tool, not patient calibration or a clinical decision system.

## Configure and run

Start with [rcr-fit.json](../examples/svzerod/rcr-fit.json). Its `pointer` is a JSON Pointer to one existing numeric value in the source case; `candidates` must be 2–12 finite, strictly increasing values in the **case's own asserted units**. The command changes only that value in each candidate case. Other values, initial conditions, observation timing, field and solver remain unchanged. The trusted solver and source case must satisfy the [0D runner's input and resource limits](svzerod-cli.md).

The observations CSV has the exact header `time,value` or `time,value,stddev`, followed by strictly increasing, finite times and finite values. Standard deviations must be positive. `objective` is either `rmse` in observation value units or `standardized_rmse`, the root mean square of residuals divided by caller-supplied standard deviations; the latter requires `stddev` on every row. Standard deviations are weights supplied by the user, not verified measurement uncertainty.

`time_scale` must be positive and `value_scale` nonzero. They and the offsets are explicit mappings: observation time = solver time × `time_scale` + `time_offset`, and observation value = solver value × `value_scale` + `value_offset`. The output is linearly interpolated at observation times, without extrapolation. Field, units, transforms and provenance are caller assertions. No automatic unit or phase detection is performed.

```sh
./target/release/hemo-sim fit-0d --solver /path/to/svzerodsolver \
  --case /private/case.json --data /private/observations.csv \
  --config /private/fit.json --output /private/new-fit-directory
```

The command tries the complete grid, sequentially, and reports the lowest score and the count of exact ties. It does not optimize between candidates or search other parameters. It does not calculate a confidence interval, posterior distribution, identifiability, model discrepancy, or uncertainty in unvaried inputs. A low score can result from non-identifiability or incorrect assumptions and does not validate a model. Reserve independently acquired data for subsequent comparison; a data-role label alone does not prove independence.

The new Unix owner-only directory contains copied snapshots of the source case, observation CSV and fit config; `candidate-000`, etc., each contain the usual 0D run plus `fit-comparison.json` with paired observations and residuals; `fit.json` contains the complete score list, chosen grid value, exact tie count, source/observation/config hashes and solver identities. It is written last. If any candidate fails, if observations are outside a candidate's time range, or if solver identity changes, the overall command fails without a completed `fit.json`; the partial directory is retained for inspection and must not be mistaken for a completed fit. An existing output directory is never reused. Individual runs retain their 120-second cooperative wall limit; twelve runs may require up to twelve such intervals plus overhead. Solver subprocess resource limits do not constitute a security sandbox.

Hashes detect accidental changes but do not authenticate their origin or all loaded libraries. Inputs and outputs can contain sensitive data; they are not de-identified and this preview is not an approved identifiable-patient-data workflow. The source solver units and parameter provenance remain the caller's responsibility.

## Reproduce the synthetic check

Build the runner and obtain the trusted native solver as described in [the 0D runner](svzerod-cli.md). The generator and audit require Python 3, while the solver and fitting command do not. Choose new paths:

```sh
cargo build --release -p hemo-sim --locked
python3 scripts/make_rcr_fit_observations.py examples/svzerod/rcr.json /tmp/heart-fit-obs
./target/release/hemo-sim fit-0d --solver /path/to/svzerodsolver \
  --case examples/svzerod/rcr.json --data /tmp/heart-fit-obs/calibration.csv \
  --config examples/svzerod/rcr-fit.json --output /tmp/heart-fit
./target/release/hemo-sim compare-data --run /tmp/heart-fit/candidate-002 \
  --data /tmp/heart-fit-obs/holdout.csv --field pressure:INFLOW:branch0_seg0 \
  --output /tmp/heart-fit-holdout --time-scale 1 --time-offset 0 \
  --value-scale 1 --value-offset 0 --time-unit 'source numerical time units' \
  --value-unit 'source numerical pressure units' --role validation \
  --provenance 'synthetic exact solution holdout, same model'
python3 scripts/audit_rcr_fit_demo.py /tmp/heart-fit-obs /tmp/heart-fit /tmp/heart-fit-holdout
```

The original fixed candidates make `candidate-002` the expected synthetic truth; for other inputs select the candidate from `fit.json`. The [predeclared protocol and result](svzerod-fit-plan.md) use an analytically integrated synthetic RCR source, not real patient measurements. Both calibration and holdout are generated from the same model; the holdout checks the workflow at disjoint times, not real-world generalization.
