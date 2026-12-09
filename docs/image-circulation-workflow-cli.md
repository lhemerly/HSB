# Synthetic svZeroDSolver pressure on an image-derived solid

This research workflow uses a completed native svZeroDSolver four-chamber run to supply pressure for a solid made from a fabricated DICOM ellipsoid. It is a **one-way replay**, not a moving-chamber pressure model: the source solver cannot respond to deformation, and pressure acts in a fixed reference direction. The source's numerical units are unverified; the time and pressure mappings below are arbitrary. The stimulus, geometry, material, fibers and clamp are illustrative. The electrical run ends at 0.02 s, after which the solid assumes no reactivation. No patient data or clinical interpretation are supported.

Prepare the synthetic segmentation, mesh and electrical run following the commands through electrical activation in [mask-to-volume-cli.md](mask-to-volume-cli.md). Run the included four-chamber example with the native solver as in [svzerod-cli.md](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/svzerod-cli.md). Then choose new output paths:

```sh
./target/release/hemo-sim electrical-dynamics \
  --mesh /private/path/demo-volume/mesh.vtu \
  --electrical-run /private/path/demo-electrical \
  --circulation-run /private/path/four-chamber-run \
  --config examples/electrical/br77-mask-svzerod.json \
  --output /private/path/demo-circulation-solid
./target/release/hemo-sim image-case-report \
  --segmentation /private/path/demo-segmentation \
  --mesh /private/path/demo-volume --electrical /private/path/demo-electrical \
  --dynamics /private/path/demo-circulation-solid \
  --circulation-run /private/path/four-chamber-run \
  --output /private/path/demo-circulation-case
```

The supplied solid configuration is specific to the fabricated mesh and its node IDs. Its `pressure:left_ventricle:aortic` field uses the source's first 0.1 time units, an arbitrary `1 s/source time unit` and `0.0001 Pa/source pressure unit`, and a +x reference traction. The nonzero initial pressure causes an initial acceleration, not an equilibrated preload. `load_trace.csv` records the applied pressure and resultant. The report verifies the saved source run, solver and case identities, source CSV, field name and mapping alongside the image and mechanics artifacts. It does not authenticate them, reread the source DICOM images, inspect frame fields, establish anatomy, or validate physics. The existing `--pressure-data` option remains available for the separate measured-waveform workflow; the two source options are mutually exclusive.

For this fabricated case, an independent audit reconstructed pressure interpolation, surface force, dynamic balance and energy/work on all 101 states. The maximum loaded versus unloaded probe displacement difference was `4.37e-6 m`. Source identities and deliberate corruption tests passed. See [the plan and results](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/image-circulation-workflow-plan.md) and [evidence](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/image-circulation-workflow.json). This does not validate the model against an external 3D solver or establish a clinical prediction. The upstream svMultiPhysics 3D run remains a separate [open comparison](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/svmultiphysics-upstream-reproduction.md).
