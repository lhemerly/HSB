# Link a segmented image to a 0D parameter fit

`hemo-sim fit-0d` can take a surface-prepared vessel case together with the seeded segmentation that produced its surface. It checks the linked file hashes and the recorded vessel-resistance edit before running the existing external svZeroDSolver fitting workflow. This is a research integration preview: the segmentation, vessel approximation, case units, observations and clinical interpretation are not validated.

## Use the linked inputs

Create a seeded segmentation and prepare its surface with the commands in [DICOM segmentation](dicom-segmentation.md) and [surface-to-vessel preparation](surface-vessel-case.md). Then substitute `--prepared` and `--segmentation` for `--case` in the [fit command](svzerod-fit.md):

```sh
./target/release/hemo-sim fit-0d --solver /path/to/svzerodsolver \
  --prepared /private/path/prepared --segmentation /private/path/segmented \
  --data /private/path/inlet-observations.csv --data /private/path/outlet-observations.csv \
  --config /private/path/fit.json --output /private/path/new-fit
```

The fit configuration and ordered data arguments still follow the one-, two-, or multi-field fitting schemas; the example above needs a multi-field v3 configuration. The linked inputs currently support `hemo-viewer segment` seeded-segmentation outputs and `hemo-sim prepare-vessel` v1–v3 outputs. Imported-labelmap receipts are not supported by this link yet. Both input directories must be complete and retained privately.

The command checks the segmentation settings, surface and mask hashes against `segmentation.json`; checks that the same surface hash appears in `geometry.json`; and checks the preparation settings, original case and prepared case hashes. It replays the single declared `BloodVessel` resistance replacement and checks that the prepared case matches it. It records the geometry-derived parameter pointer and whether the selected fit parameters change that same value. If they do, candidate cases replace the geometry value; the receipt reports this explicitly.

The output's `input-provenance` directory contains snapshots of the two reports and their small settings/source-case files. `fit.json` contains their hashes, the checked surface and mask hashes, and the segmentation report's **asserted** DICOM content-set digest. It does not copy the input DICOM, mask or surface. Hashes are not authenticated: they detect mismatched retained files but do not prove source identity, DICOM-to-segmentation computation, coordinate registration, an anatomically correct segmentation or geometry measurement. If preparation used an external centerline, its reported identity is retained but the centerline file itself is not checked by this fit. Output may contain sensitive image-derived metadata and is not an approved identifiable-patient-data workflow.

## Synthetic demonstration

A complete example is specified in [the integration protocol](imaging-to-multifield-fit-plan.md). It runs synthetic DICOM segmentation, a three-section vessel approximation, two-field fitting of the RCR boundary resistances using the established solver, and separate synthetic holdout comparisons. On the local run the analytic generator used the same prepared resistance and idealized RCR model; the source case's numerical unit conversion was arbitrary. This shows the connection and provenance checks working, not patient-specific calibration or medical validity.
