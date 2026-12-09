# Link a segmented image to a 0D parameter fit

`hemo-sim fit-0d` can take a surface-prepared vessel case together with the seeded segmentation or imported labelmap that produced its surface. It checks the linked file hashes and the recorded vessel-resistance edit before running the existing external svZeroDSolver fitting workflow. This is a research integration preview: the segmentation, vessel approximation, case units, observations and clinical interpretation are not validated.

## Use the linked inputs

Create a seeded segmentation or [import an aligned labelmap](dicom-labelmap.md), then prepare its surface with the commands in [DICOM segmentation](dicom-segmentation.md) and [surface-to-vessel preparation](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/surface-vessel-case.md). Then substitute `--prepared` and `--segmentation` for `--case` in the [fit command](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/svzerod-fit.md):

```sh
./target/release/hemo-sim fit-0d --solver /path/to/svzerodsolver \
  --prepared /private/path/prepared --segmentation /private/path/segmented \
  --data /private/path/inlet-observations.csv --data /private/path/outlet-observations.csv \
  --config /private/path/fit.json --output /private/path/new-fit
```

The fit configuration and ordered data arguments still follow the one-, two-, or multi-field fitting schemas; the example above needs a multi-field v3 configuration. The linked inputs support `hemo-viewer segment` seeded outputs or `hemo-viewer import-labelmap` outputs, together with `hemo-sim prepare-vessel` v1–v3 outputs. For imported labelmaps, add `--labelmap /private/path/original-labelmap.nrrd` to the fit command; it is required so the fitter can check the original file against `import.json`. Do not pass `--labelmap` for seeded segmentation. The segmentation directory must contain exactly one supported report. Both input directories and the original labelmap must be retained privately.

For seeded input, the command checks the settings, surface and mask hashes against `segmentation.json`. For an imported labelmap, it checks the original labelmap, surface and mask hashes against `import.json`; the labelmap is streamed with a 500,000,000-byte input cap, without a hard wall-clock deadline. It then checks that the same surface hash appears in `geometry.json` and checks the preparation settings, original case and prepared case hashes. It replays the single declared `BloodVessel` resistance replacement and checks that the prepared case matches it. It records the geometry-derived parameter pointer and whether the selected fit parameters change that same value. If they do, candidate cases replace the geometry value; the receipt reports this explicitly.

The output's `input-provenance` directory contains snapshots of the two reports and available small settings/source-case files. For imported input it retains `import.json` and the selected-label assertion; the original labelmap itself is not copied. `fit.json` contains their hashes, the checked surface and mask hashes, and the segmentation report's **asserted** DICOM content-set digest. It does not copy the input DICOM, mask or surface. Hashes are not authenticated: they detect mismatched retained files but do not prove source identity, DICOM-to-segmentation computation, coordinate registration, an anatomically correct segmentation or geometry measurement. For imported input the fitter does not independently redo the import-time alignment check. For a v3 preparation using an external VTP centerline, also pass `--centerline /private/path/original-centerline.vtp`. The fitter requires the original file, checks its hash and replays the selected line, interval, stride, scale and coordinates against the preparation receipt. The source file is not copied, so retain it privately. It reads at most 500,000,000 bytes into memory and has no hard wall-clock deadline for parsing. This verifies the selected artifact and recorded path, not registration, anatomy or the section measurements. `--centerline` is rejected for v1/v2 preparations and direct `--case` fits. Output may contain sensitive image-derived metadata and is not an approved identifiable-patient-data workflow.

A second [synthetic labelmap-to-fit check](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/labelmap-to-multifield-fit-plan.md) uses an independently written NRRD, though the label data still came from the same synthetic mask.

An optional [supplied 0D inlet waveform](svzerod-inlet.md) can be linked after the prepared vessel case; the fitter checks its source, conversion and case bytes before running. The synthetic combined workflow retains a failed first-cycle flow gate.

## Synthetic demonstration

A complete example is specified in [the integration protocol](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/imaging-to-multifield-fit-plan.md). It runs synthetic DICOM segmentation, a three-section vessel approximation, two-field fitting of the RCR boundary resistances using the established solver, and separate synthetic holdout comparisons. On the local run the analytic generator used the same prepared resistance and idealized RCR model; the source case's numerical unit conversion was arbitrary. This shows the connection and provenance checks working, not patient-specific calibration or medical validity.

A [synthetic VTP-centerline workflow](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/prepared-centerline-fit-plan.md) runs the linked fit and independently checks the selected path.
