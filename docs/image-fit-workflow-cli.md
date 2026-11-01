# Run an image-derived 0D fit in one command

`hemo-sim image-fit` prepares a vessel approximation from an existing segmented surface, optionally applies a supplied inlet waveform, and runs the existing bounded svZeroDSolver grid fit. It is a local research workflow. The caller chooses the image, surface path, solver case, unit mappings, inlet, observations and candidate parameters; the command does not infer or clinically validate them.

## Synthetic demo

Build `hemo-viewer` and `hemo-sim` and obtain a trusted native svZeroDSolver executable as described in [the 0D runner guide](svzerod-cli.md). Choose new private output paths:

```sh
cargo build --release -p hemo-viewer -p hemo-sim --locked
./target/release/hemo-viewer segment --demo \
  --config examples/segmentation-demo.json --output /private/path/demo-segmentation
./target/release/hemo-sim image-fit \
  --segmentation /private/path/demo-segmentation \
  --vessel-config examples/svzerod/dicom-demo-vtp-vessel-setup.json \
  --centerline examples/svzerod/dicom-demo-centerline.vtp \
  --case examples/svzerod/rcr.json --solver /path/to/svzerodsolver \
  --fit-config examples/svzerod/dicom-multifield-fit.json \
  --data examples/svzerod/synthetic-image-fit-inlet.csv \
  --data examples/svzerod/synthetic-image-fit-outlet.csv \
  --validation-config examples/svzerod/synthetic-image-fit-validation.json \
  --validation-data examples/svzerod/synthetic-image-fit-holdout-inlet.csv \
  --validation-data examples/svzerod/synthetic-image-fit-holdout-outlet.csv \
  --output /private/path/demo-workflow
python3 scripts/audit_image_fit_workflow.py /private/path/demo-workflow
```

The bundled calibration and holdout files were generated from the same idealized RCR model and ellipsoid-derived resistance; they are not independent measurements. This demo has a synthetic centerline and arbitrary source numerical units. The audit checks artifacts and recorded scores, not anatomical or clinical accuracy. Python is used for the optional audit; the workflow runner is Rust.

## Supply your research inputs

Prepare a segmentation with [seeded extraction](dicom-segmentation.md) or an [aligned labelmap import](dicom-labelmap.md). `--segmentation` must point to that completed directory. Supply the corresponding vessel setup JSON and existing 0D case, one to four ordered observation CSVs and a compatible `fit-0d` config. The selected surface is `surface.vtp` inside the segmentation directory. For a v3 VTP centerline setup, provide the original `--centerline FILE.vtp`; for an imported labelmap, also supply the original `--labelmap FILE.nrrd`. These files are checked against their preparation/import receipts. For a setup with inline path points, omit `--centerline`.

To replace the 0D inlet, add both `--inlet-data FLOW.csv` and `--inlet-config CONFIG.json`; neither is accepted alone. The latter declares the flow/time transforms and inlet identity as in [the inlet guide](svzerod-inlet.md). Units and registration are caller assertions. The solver can have a first-cycle initialization mismatch; the previously documented supplied-flow failure remains open.

The new output directory contains `vessel/`, optional `inlet/`, `fit/`, optional `validation/` and a last-written `workflow.json`. The workflow receipt links the source stages, best candidate and its recorded score; the full candidate records and plots remain in `fit/`. It is a finite grid and its best score is not a confidence interval or proof that parameters are identifiable. Hashes detect mismatches but are not authentication. Images, geometry, measurements and hashes can be sensitive; outputs are owner-only on Unix but are not de-identified or approved for identifiable patient data.

If a stage returns an error after output creation, partial results remain with `workflow-failure.json` naming that stage and no completed `workflow.json`. An interrupted process or failed write may leave neither receipt; never treat such a directory as complete. Existing output directories are never overwritten.


## Compare supplied holdout observations

Optionally provide `--validation-config CONFIG.json` and one to four ordered `--validation-data CSV` arguments, one for each channel in the config. The [synthetic config](../examples/svzerod/synthetic-image-fit-validation.json) shows the required field name, time/value transforms, unit labels and provenance. Each data file uses the `time,value` or `time,value,stddev` format. The command compares each channel with the selected best candidate using [compare-data](svzerod-cli.md#compare-a-run-with-observations); it interpolates without extrapolation and records the result and observation snapshot in `validation/channel-NNN/`.

The workflow rejects a holdout whose bytes match any calibration file or the supplied inlet waveform, and flags duplicate holdout bytes. It also rechecks the actual completed fit's input hashes before comparing. These checks cannot establish that different files, time points, acquisitions or subjects are independent of calibration or model selection. The `validation` role and provenance are caller assertions. Review measurement origin, units, phase and statistical independence yourself. Scores are reported without a clinical pass/fail threshold and do not establish clinical reliability. `status: completed` means the computations finished, even when scores are poor.

## Evidence and limits

The [synthetic check](image-fit-workflow-plan.md) matched all 25 solver candidate cases, outputs, receipts and comparison files to the previous manual workflow. Independent score and path checks passed. Two later [same-model holdout checks](image-fit-holdout-plan.md) also reproduced their earlier standalone comparisons. An imported-labelmap and inlet case also reproduced its manual counterpart, but used observations generated for a different waveform and had a very poor score; that was a wiring check only. The workflow does not supply anatomical segmentation, patient registration, verified physiological units, 3D coupling, uncertainty quantification or medical validation.
