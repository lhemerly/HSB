# Fit 0D parameters to observations

`hemo-sim fit-0d` runs a **trusted, separately supplied svZeroDSolver executable** for each value in a caller-specified finite grid, compares one output field with a local observation CSV, and records every candidate and its score. The runner is Rust; Python is not required for fitting. This is an experimental research tool, not patient calibration or a clinical decision system.

For a case derived from an imaging segmentation, the [linked imaging-to-fit input](imaging-to-multifield-fit.md) verifies and retains its preparation records. A [supplied 0D inlet waveform](svzerod-inlet.md) can also be linked into the fit.

## Configure and run

Start with [rcr-fit.json](../examples/svzerod/rcr-fit.json). Its `pointer` is a JSON Pointer to one existing numeric value in the source case; `candidates` must be 2–12 finite, strictly increasing values in the **case's own asserted units**. For this v1 configuration the command changes only that value in each candidate case. Other values, initial conditions, observation timing, field and solver remain unchanged. The trusted solver and source case must satisfy the [0D runner's input and resource limits](svzerod-cli.md).

The observations CSV has the exact header `time,value` or `time,value,stddev`, followed by strictly increasing, finite times and finite values. Standard deviations must be positive. `objective` is either `rmse` in observation value units or `standardized_rmse`, the root mean square of residuals divided by caller-supplied standard deviations; the latter requires `stddev` on every row. Standard deviations are weights supplied by the user, not verified measurement uncertainty.

`time_scale` must be positive and `value_scale` nonzero. They and the offsets are explicit mappings: observation time = solver time × `time_scale` + `time_offset`, and observation value = solver value × `value_scale` + `value_offset`. The output is linearly interpolated at observation times, without extrapolation. Field, units, transforms and provenance are caller assertions. No automatic unit or phase detection is performed.

```sh
./target/release/hemo-sim fit-0d --solver /path/to/svzerodsolver \
  --case /private/case.json --data /private/observations.csv \
  --config /private/fit.json --output /private/new-fit-directory
```

The command tries the complete grid, sequentially, and reports the lowest score and the count of exact ties. It does not optimize between candidates. The optional v2 joint search described below varies two parameters. Neither mode calculates a confidence interval, posterior distribution, model discrepancy, or uncertainty in unvaried inputs. A low score can result from non-identifiability or incorrect assumptions and does not validate a model. Reserve independently acquired data for subsequent comparison; a data-role label alone does not prove independence.

The new Unix owner-only directory contains copied snapshots of the source case, observation CSV and fit config; `candidate-000`, etc., each contain the usual 0D run plus `fit-comparison.json` with paired observations and residuals; `fit.json` contains the complete score list, chosen grid value, exact tie count, source/observation/config hashes and solver identities. Multi-field outputs additionally retain per-channel data snapshots and comparisons. It is written last. If any candidate fails, if observations are outside a candidate's time range, or if solver identity changes, the overall command fails without a completed `fit.json`; the partial directory is retained for inspection and must not be mistaken for a completed fit. An existing output directory is never reused. Individual runs retain their 120-second cooperative wall limit; a joint search of 25 runs may require up to 25 such intervals plus overhead. Solver subprocess resource limits do not constitute a security sandbox.

Hashes detect accidental changes but do not authenticate their origin or all loaded libraries. Inputs and outputs can contain sensitive data; they are not de-identified and this preview is not an approved identifiable-patient-data workflow. The source solver units and parameter provenance remain the caller's responsibility.

## Joint search and a score band

For a two-parameter search use schema `heart-svzerod-grid-fit-v2` and add `second_parameter`, an object with a different JSON `pointer` and its own strictly increasing `candidates`, plus a finite nonnegative `near_best_score_delta`. See [rcr-joint-fit.json](../examples/svzerod/rcr-joint-fit.json). The Cartesian product is limited to 25 solver runs. Candidate order varies the second parameter fastest; every pair, run and score is retained. The original v1 single-parameter configuration remains supported unchanged.

The v2 receipt reports the lowest-score pair and every candidate whose score is at most the best score plus the supplied delta. It also reports the minimum and maximum value of each parameter among those pairs. **The ranges are projections**: an arbitrary combination of their endpoints need not be in the selected set. Inspect `near_best.candidate_indices` and `candidate_results` together to retain parameter correlations. The score delta uses the selected objective's units, is caller-chosen, and is not a statistical confidence or credible interval. The grid can miss acceptable values between its points; a narrow band or a single best pair does not establish identifiability.

In the [synthetic joint example](svzerod-joint-fit-plan.md), five pairs with the same combined resistance fit inlet pressure nearly identically. Floating-point differences made the reported lowest pair `(120, 980)` even though the synthetic truth was `(100, 1000)`. A second, separately compared synthetic outlet-pressure field distinguishes the example pairs. The v3 mode below can incorporate multiple observation fields into the grid objective.

## Fit multiple observation fields

Use schema `heart-svzerod-grid-fit-v3` for two-parameter searches against two to four data channels. The top-level `field`, transforms, unit labels and provenance describe the first channel. List the other channels in `additional_channels`, each with its own `field`, four transforms, unit labels and provenance; [rcr-multifield-fit.json](../examples/svzerod/rcr-multifield-fit.json) is an example. Supply `--data` once per channel, in exactly that order. Each CSV must have `time,value,stddev` rows with positive standard deviations, and `objective` must be `standardized_rmse`.

The pooled objective is the square root of the mean of **all** squared residuals divided by their supplied standard deviations. Each observation contributes one term, so a channel with more samples can dominate. Standard deviations control relative weighting across fields and are caller assertions; the tool does not detect correlated errors, duplicate measurements, channel dependence or model discrepancy. Results depend on the chosen sampling and weights. The retained per-channel comparisons allow inspection of each field, and `additional_observation_files` records file hashes and labels. Every input is used for calibration, not independent validation. Select independent holdout data and use `compare-data` separately when appropriate.

For the synthetic two-field example, [the protocol](svzerod-multifield-fit-plan.md) and independent audit show that adding an outlet field selects the generating pair on this particular discrete grid. This remains a same-model numerical check, not evidence of patient identifiability or clinical accuracy. The score band is still caller-selected and is not a confidence interval.

## Compare the selected candidate with separately supplied data

For a standalone fit, optionally provide `--validation-config CONFIG.json` and one to four ordered `--validation-data CSV` options. [This example configuration](../examples/svzerod/synthetic-fit-validation.json) specifies the fields, transforms, units and caller-asserted provenance. Its schema is `heart-svzerod-fit-validation-v1`; the existing `heart-image-fit-validation-v1` schema is also accepted. Each file uses `time,value` or `time,value,stddev`, as in [compare-data](svzerod-cli.md#compare-a-run-with-observations). The data is not used to select the fit candidate.

For example, add these arguments to a compatible fit:

```sh
--validation-config examples/svzerod/synthetic-fit-validation.json \
--validation-data /path/to/holdout-inlet.csv \
--validation-data /path/to/holdout-outlet.csv
```

A successful fit is recorded in `fit.json`; the optional comparison is complete only if `validation.json` exists with `status: completed`. Its receipt identifies the exact fit and selected run and links each result under `validation/channel-NNN/`. If comparison fails after the fit, `validation-failure.json` records that failure, the command exits nonzero, and the completed fit and any partial comparisons remain. An interruption or receipt-writing failure can leave neither validation receipt; absence of `validation.json` always means the requested comparison is not complete.

The command rejects exact byte matches between evaluation files and calibration inputs or the supplied inlet waveform, and reports duplicate evaluation files. Byte inequality does not prove independent acquisition, subject, preprocessing or model selection. Role, units, timing and provenance remain caller assertions. Scores have no clinical thresholds. Inputs, results and hashes may be sensitive; this preview is not approved for identifiable patient data.

The [measured mouse check](standalone-fit-holdout-check.md) uses three previously inspected same-animal evaluation channels to exercise this path. It is not blinded or clinical validation.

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
