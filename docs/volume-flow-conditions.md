# Signed flow boundary conditions

`hemo_fields::flow_conditions` converts a supplied dimensionless nodal profile and signed SI volume flow into sparse port velocities. It is a reusable kinematic interface for future 3D coupling. It does not solve an interior field, infer pressure, advance a 3D model or provide feedback to circulation.

## Contract

`PortFlowProfile::new` borrows an exact immutable [boundary partition](volume-ports.md), selects an existing port ID and requires one finite `ProfileNode` for every vertex of that port. Input order is arbitrary; output follows ascending original mesh vertex IDs. No off-port, missing or duplicate nodes are accepted. Profiles must be rebuilt for a revised geometry or partition.

The shape is normalized to a maximum vector norm of one. Two bounded divisions preserve finite extreme-magnitude input shapes without forming an overflowing reciprocal or raw norm. Overall nonzero shape scaling, including reversal, does not change the resulting physical prescription.

For the normalized piecewise-linear shape `s`, the module integrates `J = integral(s dot n dA)` over the actual port triangles. For outward flow `Q`, it returns `u = s * Q/J` in metres per second. Positive flow leaves the 3D domain; negative flow enters it. Face normals are used individually, so a planar port is not required. A second integration checks the velocities actually returned against the requested flow. Zero flow produces zero velocity; reverse flow retains the same port identity.

The sparse result carries its profile identity, original vertex IDs, typed velocities, requested and achieved flow, and maximum speed. It supplies no values for the interior or other boundaries.

## Constraints and limits

The convention is a stationary mesh with stationary no-slip walls. Shape vectors at vertices incident to a wall must be exactly zero. Vertices shared with a different port must also be zero, allowing independent port prescriptions without conflicting values. Incident symmetry faces constrain the normalized normal component within the explicit symmetry tolerance. Tangential components inside a cap are allowed. A coarse cap containing only no-slip rim vertices cannot support a nonzero piecewise-linear profile and is rejected.

Defaults bound profile nodes to 100,000, construction boundary-face visits to 4,000,000, peak speed to 100 m/s, normalized flux efficiency to at least `1e-8`, symmetry normal error to `1e-12` and relative achieved-flow error to `1e-12`. These are numerical admission limits, not physiological suitability thresholds. Zero, tangential, cancelling and inefficient shapes, invalid limits, nonfinite values, overflow, excessive speed and flow-tolerance failures return structured errors. Cancellation returns no prescription and mutates neither the geometry nor the source circulation.

Production dependencies remain `hemo-core` and `hemo-geom`. The circulation and 0D/1D dependencies are development-only, supporting the example and integration test; no transport, storage, model or GPU dependency is added.

## Validation

The [source-pinned check record](evidence/volume-flow-checks.json) contains 260 source files and thirteen successful commands. All 26 focused field tests pass on Rust 1.99 and Rust 1.88, including eight new profile tests. Workspace Clippy with warnings denied and formatting pass on both toolchains. Tests cover signed and zero flow, discrete analytic normalization, extreme shape scaling, rotation and geometry scaling, boundary conflicts, resource limits, cancellation and both 1D segment orientations.

The [release workflow](evidence/volume-flow-workflow.json) records three prescribed flows and 42 actual observations from the existing synthetic passive 0D/1D circulation fixture. Its external node's flow is positive out of the 1D domain, so the corresponding 3D inlet request uses the opposite sign. Vessel and compartment pressures are recorded as context; neither is imposed as a 3D pressure solution. The fixture is a software interface exercise, not an anatomically matched 1D/3D experiment.

An [independent NumPy check](evidence/volume-flow-independent.json) reconstructs outward normals and lumped surface-vector weights directly from coordinates. Its 188 comparisons verify all 45 prescriptions, their fluxes, speed and wall/symmetry constraints. It treats circulation samples as inputs and does not independently revalidate that solver. Sampled instantaneous flow equality does not establish time-integrated volume conservation: the observations are not the two Heun stage fluxes required by the existing conservative coupling interface.

The [frozen comparison](evidence/volume-flow-frozen.json) reproduces all previous port outputs exactly and all previous physical-field inputs/outputs after excluding only their two measured wall times. No full-workspace test rerun, GPU rerun or trained-inference rerun is attributed to this isolated addition; earlier evidence remains bound to its source snapshot.

Reproduce the workflow with fresh output paths:

```sh
cargo +1.99.0 test --release --locked -p hemo-fields
cargo +1.99.0 run --release --locked -p hemo-fields --example volume_flow -- /tmp/volume-flow.json
python scripts/validate_volume_flow.py --input /tmp/volume-flow.json --output /tmp/volume-flow-check.json
```

The Python check requires NumPy; the archived run used Python 3.11.14 and NumPy 1.26.4. Both commands refuse to overwrite their output artifacts. Pressure-capable unsteady 3D physics, conservative time-stage exchange, anatomical correspondence, twin/API integration and independent scientific validation remain unfinished.
