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
