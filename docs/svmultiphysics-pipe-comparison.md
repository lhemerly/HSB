# Guarded pipe-reference comparison

The comparison script is ready to compare a future accepted Heart pipe trace
at the pinned reference's fifth step. It checks the pinned node-map and mesh
hashes, source-unit scales, result time, structural reference geometry and
recorded solid material before calculating unweighted original-node velocity,
pressure and displacement differences. It reports raw pressure error and a
separate mean-offset-adjusted error; the latter does not assume the offset is
physically irrelevant.

The [test plan](svmultiphysics-pipe-comparison-plan.md) uses fabricated fields
constructed from the reference. The test obtained zero differences for those
fields, recovered an imposed pressure offset and rejected wrong time,
material, geometry, nonfinite values and invalid unit scales. This validates the comparison plumbing only. A later [exploratory comparison](svmultiphysics-pipe-exploratory-comparison-plan.md) compares the independently failed fifth Heart step with the stored upstream reference; it is not a matched, accepted solver comparison. The script cannot independently establish that fluid and
mesh equations, boundary conditions, time discretization, source units or
trace provenance match. Its node-weighted metrics are not volume-weighted
accuracy measures, and it does not produce a scientific pass/fail verdict.

After a compatible accepted five-step trace exists, decompress the
[reference map](evidence/svmultiphysics-pipe-reference-nodes.json.gz) and run:

```sh
python3 scripts/compare_svmultiphysics_pipe_reference.py /tmp/heart-pipe-reference-nodes.json /tmp/heart-sv-pipe-tetra/fluid.vtu /tmp/heart-sv-pipe-tetra/solid.vtu /tmp/heart-pipe-fsi-five-steps.json /tmp/heart-pipe-comparison.json --length-m LENGTH_SCALE --mass-kg MASS_SCALE --time-s TIME_SCALE
```

Replace the scale placeholders with the chosen positive numbers. They must be
justified before drawing physical conclusions; the command does not discover
the source units. The comparison output path must not already exist.
