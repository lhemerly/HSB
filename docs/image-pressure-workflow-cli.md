# Synthetic image-to-pressure mechanics workflow

This research example connects a fabricated DICOM image through a mask and tetrahedral volume to electrical activation and three prescribed pressure scenarios. It is not a patient heart, medical device, clinical workflow, pressure-on-a-moving-chamber model, or probabilistic confidence interval. Pressure direction, unit conversions, clamp, material, fiber and stimulus are illustrative assumptions. Electrical activation stops at 0.02 s; the later solid run assumes no reactivation. There is no fluid or circulation feedback.

First create the synthetic segmentation, mesh and electrical output using the commands through electrical activation in [mask-to-volume-cli.md](mask-to-volume-cli.md). Then, with those paths represented below and new output directories:

```sh
for scenario in lower nominal upper; do
  ./target/release/hemo-sim electrical-dynamics \
    --mesh /private/path/demo-volume/mesh.vtu \
    --electrical-run /private/path/demo-electrical \
    --config examples/electrical/br77-mask-pressure-${scenario}.json \
    --pressure-data examples/electrical/synthetic-pressure-measurements.csv \
    --output /private/path/demo-${scenario}
done
./target/release/hemo-sim pressure-sensitivity \
  --lower /private/path/demo-lower --nominal /private/path/demo-nominal \
  --upper /private/path/demo-upper \
  --pressure-data examples/electrical/synthetic-pressure-measurements.csv \
  --output /private/path/demo-comparison
./target/release/hemo-sim image-case-report \
  --segmentation /private/path/demo-segmentation --mesh /private/path/demo-volume \
  --electrical /private/path/demo-electrical --dynamics /private/path/demo-nominal \
  --pressure-data examples/electrical/synthetic-pressure-measurements.csv \
  --output /private/path/demo-case-report
```

The configurations and node IDs apply only to this fabricated mesh. The case report verifies stored file hashes and selected cross-stage identities, admits the tetrahedral mesh, checks frame names and timing, and reports the declared inputs and assumptions. It does not authenticate the files, re-read the source DICOM images, establish anatomic correctness, inspect frame field contents, or independently validate the simulation physics. Source hashes and derived geometry can be linkable; do not treat this as an approved identifiable patient data workflow.

On the retained synthetic case, both pressure shifts changed a sampled displacement by approximately 2.85e-7 m. The independently reassembled pressure-sensitivity comparison passed. An initial lower-run cumulative-energy comparison failed by approximately 2.08e-19 J. A later material-energy precision correction passed the unchanged independent audit for all three cases; see [the investigation](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/image-pressure-energy-investigation.md). The original failure remains recorded. See [the plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/image-pressure-workflow-plan.md) and [machine-readable evidence](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/image-pressure-workflow.json).
