# Link a selected centerline to an image-derived 0D fit

The existing image-to-fit command verifies segmentation, surface, vessel setup and numeric case replacement, but an imported VTP centerline is only asserted in the geometry receipt. Extend `fit-0d` to require the original `--centerline` for v3 vessel preparations, check its bytes and reapply the recorded line, interval, stride and coordinate scale against the retained setup, and compare the complete selected-line metadata with the preparation receipt. Reject missing, altered or mismatched centerlines before creating a fit directory; reject `--centerline` for other preparation modes and direct cases. Preserve existing seeded and imported-labelmap behavior, including the combination of `--labelmap`, `--centerline` and optional inlet arguments. Retain hashes and selection metadata without copying the original centerline into the output.

Before running, use the existing synthetic DICOM ellipsoid, an explicitly selected straight VTP line in the same LPS metre frame as the earlier point-list example, three-section vessel preparation, the existing synthetic two-field RCR observations and the native svZeroDSolver fit. The data and numerical unit assumptions are synthetic. Check all 25 candidates and the geometry/centerline links, and reject missing, modified and wrong-selection centerlines before solver execution. Also run existing prepared-fit and hemo-sim tests. This verifies artifact identity and selected-line replay, not patient-data handling, DICOM-to-mask correctness, anatomical registration, geometry measurement, statistical identifiability or clinical validation.

## Observed result

The synthetic DICOM surface and two-point VTP path yielded three measured sections and a derived resistance of `0.00820430394` in arbitrary source units. All 25 native svZeroDSolver candidates completed. An independent score audit selected `(Rp,Rd)=(1000,1000)` uniquely with combined standardized RMSE `0.10627` and two same-model holdout RMSE values of `0.10672`. A separate parser independently checked the input line hash, indices, scaled points, section-length sum and fit receipt. Missing, modified and wrong-selection files and a centerline supplied to a direct case were rejected before the test solver started.

A separate imported-labelmap plus centerline plus supplied-inlet run completed all 25 candidates and retained the three input links. That wiring check deliberately reused observations generated for a different flow waveform; its best standardized score was about `22854.6` and is not a valid fit or accuracy check. The older synthetic supplied-inlet startup and coarse-grid failures remain unchanged. The [evidence](evidence/prepared-centerline-fit.json) records the input and output hashes. The strict Clippy run stopped on an existing `collapsible_if` warning in `hemo-geom`, before checking `hemo-sim`; the hemo-sim tests passed.

Reproduce with new paths, a trusted native svZeroDSolver and the synthetic segmentation from [the imaging guide](imaging-to-multifield-fit-plan.md):

```sh
./target/release/hemo-sim prepare-vessel --surface /private/path/segmented/surface.vtp \
  --centerline examples/svzerod/dicom-demo-centerline.vtp \
  --config examples/svzerod/dicom-demo-vtp-vessel-setup.json \
  --case examples/svzerod/rcr.json --output /private/path/prepared-v3
python3 scripts/make_imaging_fit_observations.py /private/path/prepared-v3 /private/path/observations
./target/release/hemo-sim fit-0d --solver /path/to/svzerodsolver \
  --prepared /private/path/prepared-v3 --segmentation /private/path/segmented \
  --centerline examples/svzerod/dicom-demo-centerline.vtp \
  --data /private/path/observations/calibration-inlet.csv \
  --data /private/path/observations/calibration-outlet.csv \
  --config examples/svzerod/dicom-multifield-fit.json --output /private/path/fit-v3
python3 scripts/audit_prepared_centerline_fit.py examples/svzerod/dicom-demo-centerline.vtp /private/path/prepared-v3 /private/path/fit-v3
```

The example uses an idealized ellipsoid and same-model synthetic observations. The path and coordinate frame are asserted; this does not establish real-patient registration, segmentation accuracy, physiological validity or safe clinical use.
