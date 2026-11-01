# Human flow pilot: fixed ten-case extension

## Protocol recorded before fetching cases P2–P10

Test the same simplified research circuit and processing in the [single-case pilot](human-4d-flow-circulation.md) on the first ten numbered public input files in the authors' pinned repository, P1 through P10. P1 has already been inspected and influenced the pilot's endpoint tolerance; P2–P10 are further subjects from the same study, not an external dataset or clinical validation cohort. Source files and results remain private. Obtain each directly from the authors' repository at commit `395ebf587849d7ee92d94a13ecfb1eaedea5622b` and record its SHA-256. Select by filename only, without screening on outcome.

Apply the same 15 mL/s endpoint tolerance, 40-sample input and matching-time checks, single-vessel resistance, compliance, RCR split, ten-cycle duration and solver settings. Do not modify or fit parameters based on downstream flow. Report all failures with their stage and count, not only successful runs. For each successful run, compare all source ascending-aorta samples against the final simulated cycle, using the same interpolation and transformation as the first pilot. Report across-case statistics of RMSE and bias, and the inlet constraint RMSE and maximum cycle-boundary error. Verify a separate calculation of residuals for every successful case. Report numerical errors without asserting a clinically acceptable threshold. No result is an independently acquired outcome: the comparison and prescribed inlet come from the same acquisition for each subject. The source measurements and model parameters are related to the upstream input, and the simplified circuit is not the authors' full published model.

The download and format check for the separate anatomy/phase-contrast dataset remains pending because its browser download was blocked; this extension does not provide actual images or an image-to-model workflow.

## Initial result and declared follow-up

The initial run completed and independently checked 4 of 10 cases. Four stopped during preparation and two stopped at downstream comparison. For the latter, final observation times exceeded the transformed final solver time by approximately `2.22e-16` and `4.44e-16` seconds. Two preparation failures were caused by inspecting unused data fields: one unrelated field has a different numeric type and another contains nonfinite values. The other two cases exceeded the declared 15 mL/s inlet endpoint tolerance.

Before rerunning, change the preparer to validate only fields used in this protocol, while still validating those fields' type, shape and finiteness. Add the comparison command's explicit endpoint-snap option and set it to `1e-12` seconds for this follow-up. It evaluates a point just outside the result at the nearest solver endpoint and records the shift; it does not change the waveform or model. Keep every other setting and selection unchanged, retain the initial failed results, and do not change the 15 mL/s waveform tolerance for the other two cases. Report the follow-up separately and audit every successful comparison.

## Follow-up result

The follow-up completed and independently checked **6 of 10** cases. Two needed an endpoint snap; their shifts were `2.22e-16` and `4.44e-16` seconds. The four remaining cases failed preparation because their inlet waveform endpoint differences exceed 15 mL/s. Two of those failures were only exposed after the unused-field parser errors were corrected. The 15 mL/s limit was selected after inspecting P1 and is not a general quality criterion; these exclusions demonstrate limited coverage. The six-case results are conditional on that selection and must not be generalized to all ten subjects.

For the six completed cases, downstream flow RMSE ranged from 20.30 to 36.64 mL/s (median 25.46); bias ranged from -12.57 to 12.78 mL/s (median 6.13). The inlet constraint RMSE ranged from 1.33 to 1.95 mL/s. These values describe same-acquisition comparisons, with no independent outcome or clinical threshold. An independent Python calculation reproduced all 40 interpolated predictions, endpoint shifts and scores in each successful run. It is an arithmetic cross-check, not independent physical validation.

## Reproduce the follow-up

Obtain the original P1–P10 files from the [authors' pinned repository](https://github.com/kajtu/cardiovascularavatar_T2D_HT/tree/395ebf587849d7ee92d94a13ecfb1eaedea5622b/Data), review applicable data terms, and save them as `P1.mat` through `P10.mat` in a private directory. The runner checks the ten source SHA-256 values embedded in the script. Install the [0D runner and solver](svzerod-cli.md), and run with new private output paths:

```sh
cargo build --release -p hemo-sim --locked
python3 scripts/run_tunedal_cohort.py \
  --source-dir /private/path/input \
  --solver /path/to/svzerodsolver \
  --hemo-sim target/release/hemo-sim \
  --output /private/path/new-cohort-results
```

The script returns a nonzero status if any case fails, after recording all cases in `cohort.json` and saving private stage logs. It applies the follow-up tolerance above; the original strict run is described separately. The output contains subject-level information and must remain protected. This pilot uses the same publicly released processed curves as the source study, rather than raw MRI or a separate clinical outcome.

## Declared discontinuity sensitivity study

The preceding exclusion threshold was chosen after inspecting P1 and is not a medical cutoff. To assess its consequences, rerun the same ten selected sources and same circuit with an explicit opt-in that sets each case's allowed inlet endpoint gap equal to its measured gap. This is a sensitivity study of the same data, declared after observing which cases failed: no waveform smoothing, fitting or replacement is allowed. Report all failures, the full-cohort result and the distribution of admitted endpoint gaps. A jump remains when the solver repeats the input; its instantaneous boundary value may differ from the recorded last sample. Record the endpoint gap and selected tolerance in each private preparation receipt, and the opt-in in the cohort report. Do not describe this policy as an acceptable error criterion.

For each completed case, verify the full 40-point downstream and inlet comparisons and separately report the RMSE over the 38 interior points as a seam diagnostic, not a replacement for the full score. Compare the solver's ninth and tenth cycles at corresponding stored time samples for downstream flow and outlet pressure, reporting the maximum absolute differences. This checks a final-cycle repeatability indicator only: it is not temporal convergence or clinical validation. Retain the prior strict result unchanged and present the later full-cohort result separately.

## Declared periodic-closure comparison

The discontinuity study completed ten cases and exposed that output at the nominal final cycle boundary can correspond to either end of the supplied waveform. As a separate, post-observation sensitivity study, compare against a symmetric closure policy: replace *both* the first and last inlet flow samples by their arithmetic mean, preserving all 38 interior samples. Keep the original source waveform for comparison, retain the original pressure-derived parameters, topology and all solver settings, and apply the same policy to all ten cases without choosing cases or tuning against downstream measurements. Record the original endpoint gap, applied changes and the change in piecewise-linear integrated inlet volume per cycle. The closure is an illustrative data-processing assumption, not a measurement or a physiologically verified correction. Save both the original and modified waveform locally, identify which one was imposed, compare both solver results to the same original observations, and report paired differences in downstream error and cycle-repeatability indicators. Do not select a winner or assert clinical accuracy from this single dataset.

## Observed paired study

Both policies completed all ten cases. Their original inlet endpoint gaps ranged from 5.93 to 34.52 mL/s; the previously selected 15 mL/s limit excludes four. With the original discontinuities imposed, the inlet output at the nominal 9T and 10T boundaries matched the original first sample at both boundaries in three cases, the last sample at both boundaries in five, and the last then first sample in two. The [upstream v3.2 parameter implementation](https://github.com/SimVascular/svZeroDSolver/blob/62aecfece16302879257dc4b6a8a93ea19ebf19d/src/model/Parameter.cpp) computes periodic time with `fmod`, consistent with sensitivity at a discontinuity. The comparison did not instrument the binary's internal times, so it does not by itself prove the detailed cause for each boundary choice. The local solver executable SHA-256 was `a394c7c81e94ad992cdeb3c7f9777a9c01d30952862bea9c5e5a5cc9df10a65a`.

| Quantity | Original discontinuous inlet | Symmetrically closed inlet |
| --- | --- | --- |
| Downstream 40-point flow RMSE, median (range), mL/s | 26.76 (18.82–62.25) | 26.69 (18.84–62.42) |
| Downstream 38-point interior RMSE, median (range), mL/s | 27.31 (19.03–63.64) | 27.28 (18.98–63.62) |
| Maximum ninth-to-tenth-cycle downstream flow difference, median (range), mL/s | 0.760 (0.0030–7.853) | 0.0036 (0.00085–0.00876) |
| Maximum ninth-to-tenth-cycle outlet pressure difference, median (range), mmHg | 0.240 (0.128–0.965) | 0.129 (0.053–0.185) |

For each case, closed-minus-original downstream RMSE ranged from -0.110 to +0.168 mL/s, with median -0.0089 mL/s. The measured change in piecewise-linear cycle inlet volume was no more than `1.5e-14` mL in absolute value for these particular time grids. This near-zero result is specific to this data and symmetric edit; the pressure-derived circuit parameters still use the original values. The smaller cycle-to-cycle differences show sensitivity to this preprocessing choice, not temporal convergence or physical correctness. Both comparisons use same-acquisition measurements; no independent clinical outcome or acceptance threshold is available.

The separate audit checks that the two source observation files and solver executables match, the case JSON differs only at the two inlet endpoints, saved solver output matches its receipt, and all 1,600 observation-pair calculations and cycle indicators can be recomputed. It verifies arithmetic and run identity, not biological accuracy or data-use rights. No subject-level files or results are committed.

To reproduce both policies with the same private source directory and solver as above, choose two new output paths and run:

```sh
python3 scripts/run_tunedal_cohort.py --source-dir /private/path/input \
  --solver /path/to/svzerodsolver --hemo-sim target/release/hemo-sim \
  --output /private/path/discontinuous --acknowledge-discontinuous-inlet
python3 scripts/run_tunedal_cohort.py --source-dir /private/path/input \
  --solver /path/to/svzerodsolver --hemo-sim target/release/hemo-sim \
  --output /private/path/closed --close-inlet-endpoints
python3 scripts/audit_tunedal_closure.py /private/path/discontinuous /private/path/closed
```

The opt-in flags are mutually exclusive. The default remains the strict 15 mL/s pilot limit. For the closure option, `valve.csv` retains the source measurements and `valve-closed.csv` is imposed on the solver; `preparation.json` records endpoint changes and volume change. All outputs are private research data.
