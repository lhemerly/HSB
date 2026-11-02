# Prescribed contraction on image-derived anatomy

Current source adds prescribed active fiber stress to the owned anatomy/model/run
API. It reuses svMultiPhysics's `UniformUnsteady` active-stress model, with the
existing neo-Hookean/ST91 passive matrix and inertial integrator. Preparation and
execution remain Rust plus the native solver. The v25 archive predates this feature;
the [v26 archive](linux-preview.md) includes it and its packaged controls.

Supply `constitutive_model: "neo_hookean_st91"`, explicit
[`dynamics`](native-transient-solid.md) and this additional setup fragment:

```json
{
  "active_fiber_stress": {
    "peak_second_piola_stress_pa": 1000,
    "ramp_seconds": 0.006,
    "fibers": {"type": "uniform_lps", "direction": [1, 0, 0]}
  }
}
```

The complete [CT example](../examples/native-solid/ct-myocardium-active-ramp-setup.json)
also declares material, density, pressure, artificial supports and reference-state
assumptions. Its laboratory x direction is synthetic; it is not an inferred
myocardial fiber field. Existing model-upload and run routes are unchanged.

Alternatively, upload a matching tetrahedral `mesh` whose VTU `CellData` contains
one three-component fiber vector per source tetrahedron, and select:

```json
{"type": "mesh_cell_data_lps", "array": "MY_FIBERS"}
```

This replaces the `fibers` object. Vectors must be finite, expressed in the source
LPS basis, and have unit norm within `1e-6`. Missing arrays, wrong association,
wrong component/count, zero vectors and non-unit vectors reject. No normalization,
registration or point-to-cell interpolation is performed. Supplied cell order and
vector values are bound by source-mesh and ordered-vector hashes. Both input modes
write native `FIB_DIR` into the generated main mesh in the same cell order.
Generated `mesh_id` inputs can use explicit uniform fibers; spatial fields require
an annotated uploaded mesh. Anatomy replacement does not change retained models.

The native stress law adds `S_active = T(t) f0 ⊗ f0` to second Piola stress;
the corresponding first Piola contribution is `T(t) (F f0) ⊗ f0`. Positive `T`
produces contraction in a traction-free fiber direction. It is a prescribed
reference-stress coefficient, not a measured Cauchy tension or calibrated
contractility. Its peak is positive and at most `1e10` Pa; ramp duration is positive
and no longer than the run. The default waveform rises linearly from zero and
stays at the declared peak. Alternatively, replace `ramp_seconds` with
[`cycle_period_seconds`](native-active-cycle.md) for repeated contraction and relaxation.
The generated native time table shifts the endpoint clock by
`dt/3`, aligning activation with the generalized-alpha force stage, as for pressure.
The frame index records the coefficient at each physical output time. Existing
motion fields, stopping checks, ownership and restart retrieval apply. Pure active
loading with appropriate supports is allowed without applied pressure.

## Numerical evidence

The [17-case component study](evidence/native-active-acceptance.json) passes:

- Twelve homogeneous held-load controls on three meshes, three orthogonal fiber
  directions and two peak stresses. Endpoint displacements agree with an
  independently solved finite-strain equilibrium within the declared gates.
- One spatial two-zone cell field, with exact field binding and a displacement
  response that differs from the uniform field on identical geometry.
- Four time grids against an independently assembled small-amplitude P1
  consistent-mass modal solution. Finest-grid errors are 0.0253% displacement,
  0.0549% velocity and 1.10% acceleration; refinement gates pass.

All held/spatial steps additionally pass independent active/passive force,
inertia, reaction, kinematic and positive-Jacobian checks. The initial four-step
held endpoint failed; its [original protocol](evidence/native-active-fiber-protocol.json)
is retained. The [16-step follow-up](evidence/native-active-fiber-protocol-v2.json)
keeps the same gates and permits numerical transients to decay. Those one-second
steps verify held equilibrium, not resolved cardiac dynamics. Temporal accuracy
is checked separately. The frozen temporal protocol retains legacy passive field
names and two stale limitation strings; the acceptance evidence records their
correction and the actual active-only, single-mesh experiment.

Both [synthetic API controls](evidence/native-active-synthetic-api.json), uniform
and spatial-cell fibers, pass native execution, six saved frames, ownership,
snapshot preservation, restart hashes and independent 12-step balance checks.
The [corrected CT control](evidence/native-active-ct-api.json) also completes on
189,596 vertices and 763,223 tetrahedra: six 2 ms steps, three saved frames, exact
binding of 100,223 LV pressure facets, all-step active force/inertia/kinematic
checks and all 68 artifact downloads after restart. Native execution on CPU takes
465.98 seconds; the complete API test takes 710.09 seconds. Reconstruction/correction
records are reused unchanged; inference is not rerun in this continuation.

Reproduce the component study with a newly built runner and a new private output:

```sh
python3 scripts/run_native_active_acceptance.py \
  --heart /path/to/current/hemo-sim \
  --native-config /private/native-runtime.json \
  --output /private/new-active-controls
```

[Focused verification](evidence/native-active-verification.json) records Rust,
codec, store, API and native controls. Python/NumPy are development references.
Native fiber-direction output interpolation is disabled; source cell fields are
checked directly. The selected native model and pinned implementation are
documented in [svMultiPhysics](https://simvascular.github.io/svMultiPhysics/class_active_stress_uniform_unsteady.html).

An [external lifeX proposal](native-fiber-proposals.md) now provides a spatial
field on the exact public MRI mesh. Its four-step native/API control passes
independent balance/interface/source-cell checks and all model/run downloads after
restart. Field generation remains outside the API; landmark assumptions and
low-coherence cells require review.

The original profile prescribes a ramp and hold; a separate
[periodic profile](native-active-cycle.md) adds a complete prescribed stress cycle.
Neither supplies electrical/calcium feedback, biological fiber inference,
anisotropic passive tissue, prestress identification, valves or fluid/circulation
coupling on the reconstructed anatomy. Anatomical convergence, measured patient
physiology, GPU execution and medical validation remain open.
