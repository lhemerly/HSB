# Synthetic imaging-to-multifield-fit integration check

Before executing, run the bundled synthetic DICOM ellipsoid through seeded segmentation and three-section vessel preparation, retaining its geometry-derived resistance in the prepared R–RCR case. Independently generate inlet/outlet pressure observations using the exact piecewise-linear RCR equations with that resistance and synthetic true `Rp=1000`, `Rd=1000`, `C=0.0001`, `Pd=0`, assuming observation standard deviation 1. Use a 5×5 grid `[980,990,1000,1010,1020]` for each RCR resistance. Both inlet and outlet observations are fitting inputs; their separate holdout times are disjoint from both training time sets. The 0D case units and resistance conversion are arbitrary numerical assertions, and the synthetic ellipsoid is not a heart or anatomical vessel.

Require the segmentation and prepared vessel hashes to match the actual surface, mask, settings, original case and edited case; the fit must retain their receipt snapshots and report that neither optimized parameter varies the geometry-derived resistance. Check every candidate retains that resistance and changes only the two selected boundary parameters. Require all 25 solver runs, a unique near-best pair `(1000,1000)` under score delta 0.01, combined standardized training RMSE below 0.2 and each holdout RMSE below 0.2. An independent audit must recompute every candidate score, inspect the receipt links, and verify disjoint training/holdout times. The thresholds are informed by earlier synthetic RCR studies. All data derive from the same idealized mathematical model; this is an integration check, not an independently measured patient or clinical validation.

## Observed result

The synthetic seeded DICOM surface and three-section preparation completed. Its assumed equivalent-tube resistance was `0.00820430394` in the case's arbitrary numerical units. All 25 external solver candidates retained that resistance and changed only the selected `Rp` and `Rd`. The unique pair inside the declared score band was `(1000,1000)`, with combined standardized RMSE `0.1062701`; the next-lowest score was `16.5951`. The inlet and outlet holdout scores were each `0.1067228`.

An independent audit checked the linked file hashes and snapshot copies, reassembled the section-resistance formula, checked the complete candidate cases and both fields' pooled scores, and confirmed that the fitting and holdout times did not overlap. The [receipt](evidence/imaging-to-multifield-fit.json) records the result. It does not independently establish that the asserted DICOM files produced the segmentation, or that this synthetic model represents anatomy or patients. The previous failed [CT segmentation refinement gate](ct-to-1d-phantom-plan.md) remains open.

To reproduce with new paths and the trusted native solver:

```sh
cargo build --release -p hemo-viewer -p hemo-sim --locked
./target/release/hemo-viewer segment --demo --config examples/segmentation-demo.json --output /tmp/heart-image-seg
./target/release/hemo-sim prepare-vessel --surface /tmp/heart-image-seg/surface.vtp --config examples/svzerod/dicom-demo-vessel-setup.json --case examples/svzerod/rcr.json --output /tmp/heart-image-prepared
python3 scripts/make_imaging_fit_observations.py /tmp/heart-image-prepared /tmp/heart-image-obs
./target/release/hemo-sim fit-0d --solver /path/to/svzerodsolver --prepared /tmp/heart-image-prepared --segmentation /tmp/heart-image-seg --data /tmp/heart-image-obs/calibration-inlet.csv --data /tmp/heart-image-obs/calibration-outlet.csv --config examples/svzerod/dicom-multifield-fit.json --output /tmp/heart-image-fit
./target/release/hemo-sim compare-data --run /tmp/heart-image-fit/candidate-012 --data /tmp/heart-image-obs/holdout-inlet.csv --field pressure:INFLOW:branch0_seg0 --output /tmp/heart-image-holdout-inlet --time-scale 1 --time-offset 0 --value-scale 1 --value-offset 0 --time-unit 'source numerical time units' --value-unit 'source numerical pressure units' --role validation --provenance 'synthetic imaging-derived RCR inlet holdout'
./target/release/hemo-sim compare-data --run /tmp/heart-image-fit/candidate-012 --data /tmp/heart-image-obs/holdout-outlet.csv --field pressure:branch0_seg0:OUT --output /tmp/heart-image-holdout-outlet --time-scale 1 --time-offset 0 --value-scale 1 --value-offset 0 --time-unit 'source numerical time units' --value-unit 'source numerical pressure units' --role validation --provenance 'synthetic imaging-derived RCR outlet holdout'
python3 scripts/audit_imaging_multifield_fit_demo.py /tmp/heart-image-seg /tmp/heart-image-prepared /tmp/heart-image-obs /tmp/heart-image-fit /tmp/heart-image-holdout-inlet /tmp/heart-image-holdout-outlet
```
