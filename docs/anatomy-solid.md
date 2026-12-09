# Prepare a native solid case from imported anatomy

`hemo-sim prepare-anatomy-solid` connects an imported labelmap surface to a
supplied tetrahedral mesh and prepares the existing `solid-3d` solver input.
The command runs in Rust without a Python interpreter. It verifies exact
boundary correspondence and requires explicit material, supports, loads and
research assumptions. It does not generate a mesh, infer anatomical boundary
names or establish a tissue model.

This is the next preparation step after the [anatomy API](exam-anatomy-api.md).
The [native exam API](exam-solid-api.md) now exposes owned model preparation,
execution and private result retrieval using these commands. The client is
implemented; browser/network acceptance and a successful reviewed exam-derived
heart simulation remain open. A separate [CT-derived atrial geometry control](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/cemrg-atrial-control.md)
now completes locally under an explicit solid face-complex contract; that path
does not change this anatomy-matching contract or the retained MRI failures.

## Inputs and geometry contract

Supply the anatomy's `anatomy.json` report and `surface.vtp`, plus a linear
tetrahedral VTU in LPS metres. The [Rust meshing command](anatomy-meshing.md)
can produce that VTU through a separately installed TetGen and exact-boundary
checks. An older
CLI `import.json` with the same imported-labelmap schema also works. The
[TetGen research workflow](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/tetgen-preclinical-probe.md) describes the meshing
path used for the retained preclinical example; TetGen is not bundled.

The report's surface SHA-256 and coordinate declaration must match. Every
original anatomy surface vertex must remain at exactly the same coordinates on
the volume boundary. Exterior facets may be unchanged or subdivided into verified
oriented planar partitions, as specified by the [meshing correspondence checks](anatomy-meshing.md).
No snapping or approximate replacement of source coordinates is permitted.
Duplicate coordinates are rejected. Label-interface selections follow all admitted
descendants of each selected source facet. The positive tetrahedral volume and
oriented surface volume must agree within `1e-8` relative error. These checks
establish correspondence and admission, not segmentation quality, nonadjacent
intersection absence or anatomical truth.

There is no fixed vertex or tetrahedron count cap. Representable indices, checked
size arithmetic, finite geometry and topology checks remain. Host resource budgets
are separate: 100 MB mesh input and generated case JSON, 250 MB decoded VTU arrays, 1 MB anatomy report,
16 MB setup JSON and 64 boundary groups. VTP decoding has no additional geometry
size ceiling; callers must provide process/storage budgets.

## Explicit setup

Current source supports optional `constitutive_model: "neo_hookean_st91"` with
explicit `follower_pressure` loads, as described in
[passive finite-strain mechanics](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/native-passive-solid.md). Omitting the model
selects linear elasticity with the existing `normal_traction` semantics. The
complete [CT passive setup](../examples/native-solid/ct-myocardium-passive-setup.json)
uses artificial supports, an asserted stress-free reference and arbitrary isotropic
properties. These choices require independent justification for patient prediction.

Current source also accepts an explicit `dynamics` object with the neo-Hookean
material, as described in [passive transient mechanics](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/native-transient-solid.md).
It declares reference density, physical time controls, pressure-ramp duration and
saved-frame cadence. Omitting it preserves the static setup below.

With that material and dynamics, optional
[`active_fiber_stress`](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/native-active-solid.md) adds prescribed contraction using
explicit uniform LPS fibers or a three-component source VTU cell array. The
preparation step validates the field and retains its source/order hashes. The
[active CT setup](../examples/native-solid/ct-myocardium-active-ramp-setup.json)
uses synthetic laboratory directions and explicit numerical-control assumptions.

The setup schema is `heart-anatomy-solid-setup-v1`. For example:

```json
{
  "schema": "heart-anatomy-solid-setup-v1",
  "coordinate_units": "m",
  "young_modulus_pa": 100000,
  "poisson_ratio": 0.3,
  "acknowledge_research_only": true,
  "assumptions": ["Illustrative arbitrary material and load; not calibrated tissue."],
  "boundaries": [
    {
      "selection": {
        "type": "plane",
        "origin_m": [0, 0, 0],
        "normal": [1, 0, 0],
        "tolerance_m": 0.000000001
      },
      "condition": {"type": "zero_displacement", "directions": [true, true, true]}
    },
    {
      "selection": {"type": "remaining"},
      "condition": {"type": "normal_traction", "outward_pa": 1}
    }
  ]
}
```

That plane is merely syntax illustrating a caller-selected support; it is not
an anatomical recommendation. A plane selects faces whose three vertices lie
within its tolerance, in `(0, 1e-5]` metres. `faces` selection accepts explicit
zero-based source-volume point triplets; `remaining` selects unassigned boundary
faces. Empty, overlapping and non-boundary selections reject. Native material
bounds and load-sign conventions remain those in [native solid mechanics](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/native-solid.md).

Every disconnected solid must have all six rigid-body modes removed by its own
specified constraints. The adapter accepts multiple independent solids only
under that check; it does not introduce contact or attachment between them.
Unconstrained components still reject. One to sixteen nonempty assumption
strings are required, each at most 512 bytes. Unknown setup fields and duplicate JSON fields reject. Numerical admission cannot verify the assumptions.

```sh
target/release/hemo-sim prepare-anatomy-solid \
  --anatomy-report /private/anatomy/anatomy.json \
  --surface /private/anatomy/surface.vtp \
  --mesh /private/meshing/mesh.vtu \
  --setup /private/setup.json --output /private/new-solid-case
```

The new private directory retains `anatomy.json`, `source-surface.vtp`,
`mesh.vtu`, `setup.json`, the native `case.json` and `preparation.json`. The
preparation receipt records exact hashes, boundary counts, correspondence,
volumes, source context and assumptions. Input reports are caller assertions,
not authenticated exam identities. The native exam API obtains its source
context from owned exam storage. Files contain image-derived research data and
must remain private.

Multi-region anatomy can also retain [numeric surface interfaces](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/label-interface-pressure.md).
Select one with `{"type":"surface_interface","adjacent_label":2}` in the setup.
The selector requires a complete, non-overlapping provenance partition bound to
the exact source surface. Mixed/unknown interfaces are never assigned a region
automatically. Positive cavity-side pressure uses negative `outward_pa`; leave
other unconstrained faces unassigned for natural zero traction. Update the Rust
runner together with the API to use this selector.

## Execute with the existing native backend

Pass the prepared `case.json` to `solid-3d` with trusted solver/runtime paths.
The default backend is the original FSILS conjugate-gradient path. Optional
`--linear-backend petsc-gamg` and `petsc-ilu` use existing PETSc GMRES with,
respectively, aggregation multigrid or level-one incomplete LU. They require
the matching PETSc-enabled source-build record and its recorded library directory.
The PETSc library digest is checked before launch. Both profiles retain
`rtol=1e-12`, `atol=1e-18`, restart 100 and 2,000 Krylov iterations. PETSc errors
abort before unaccepted output; arbitrary options files are not caller inputs.

`--resource-profile standard` preserves the 90 CPU/120 wall-second limit.
The separately declared `anatomy` profile permits 600 CPU/660 wall seconds.
Both use one MPI rank and an 8 GiB address-space limit. Larger budgets do not
establish convergence or accuracy. GPU execution is not supported by these
profiles and is never silently claimed.

`--cancel-file FILE` requests cancellation when that file appears. The driver
kills and reaps its native child and writes a cancelled receipt. Linux
`setpriv --pdeathsig KILL` plus a parent-identity guard stops native computation
if the Rust runner is terminated; no credentials or privileges are changed.
The runtime therefore needs `setpriv` and `prlimit` from util-linux. These
lifecycle checks also support the native exam API.

## Observed evidence and current blocker

The [aggregate receipt](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/anatomy-solid-preparation.json) links these checks:

- The retained preclinical MRI mesh preserves all 66,760 source surface vertices
  and 133,496 boundary facets. Preparation admits its 80,594 nodes and 285,611
  tetrahedra under the existing limits.
- An independent graph check finds **22 disconnected components**. The original
  single-solid preparation correctly rejects. The follow-up preserves every
  component, explicitly clamps the satellite surfaces and truncated main-solid
  end faces, and applies a 1 Pa outward-normal load to the remaining main surface.
  E=100,000 Pa and nu=0.3 are arbitrary test assumptions.
- **No successful MRI mechanics result is accepted.** Standard FSILS and GAMG
  attempts end unsuccessfully around the original CPU budget. With the larger
  profile, GAMG and ILU both reach `DIVERGED_ITS` at 2,000 iterations and abort
  before writing a native result. All attempts remain retained.
- Five original analytical FSILS controls still pass. The small PETSc/GAMG and
  ILU cube controls pass independent reconstructed force, reaction, energy/work,
  constraint, strain, geometry and pseudo-step checks.
- Unit and lifecycle tests cover correspondence rejection, missing support,
  per-component constraints, cancellation and runner termination. Browser
  appearance remains unverified; native API execution has separate evidence.

The MRI mask also retains its known contour defects and uncertain anatomical
meaning. Those issues are not repaired by a successful mesh conversion.
[PETSc documents](https://petsc.org/release/manualpages/PC/PCGAMG/) that vector
elasticity multigrid benefits from block size and near-nullspace/coordinate
information. The pinned bridge sets block size but does not provide those
elasticity near-nullspace modes. This is a candidate performance gap; its causal
role in these failures has not been isolated. Source-aware segmentation review
and a suitable robust linear-solver path remain necessary before accepting this
image-derived case. The prepared-case and failure-reporting workflow is now exposed through the
native exam API; further numerical tuning remains separate.
