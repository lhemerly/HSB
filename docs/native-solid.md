# Native 3D solid mechanics

Heart's `solid-3d` command runs **svMultiPhysics** for static, isotropic,
small-strain linear elasticity. Supply a tetrahedral mesh, material properties,
explicit boundary faces, fixed directions and normal surface loads. Rust admits
the model, writes native solver inputs, launches the trusted native solver and
creates an offline result page. Python is not required at runtime.

Current source also supports explicitly selected
[neo-Hookean/ST91 finite-strain solids](native-passive-solid.md) with deformed-surface
follower pressure. That extension has separate analytical and CT API controls;
the linear examples and evidence below keep their original scope. The v24 archive
predates the finite-strain extension.

The separately selected `heart-native-solid-face-complex-v1` case schema also
supports explicit local solid research on oriented face complexes with singular
boundary edges/vertices. It preserves element and face checks, requires six
constrained rigid modes in every face-connected body and reports the topology
exception. Default manifold and exam/anatomy admission remain strict. The
[CT-derived atrial control](cemrg-atrial-control.md) documents a successful native
case, unchanged independent force/energy gates and its modeling limitations.

This native solid feature is useful for controlled elastic-load studies.
It does not infer cardiac tissue properties or fibers, or provide activation,
inertia or fluid coupling. It is a research feature and has no medical-use acceptance.

## Try the included analytical example

Build `cargo build --release -p hemo-sim --locked`. Install a trusted compatible
svMultiPhysics binary and its runtime libraries separately; the tested
[source-pinned build instructions](svmultiphysics-source-build.md) describe the
local dependency profile. Then run:

```sh
target/release/hemo-sim prepare-solid-demo \
  --divisions 4 --output /tmp/heart-solid-case

target/release/hemo-sim solid-3d \
  --solver /path/to/svmultiphysics \
  --case /tmp/heart-solid-case/case.json \
  --runtime-prefix /path/to/openmpi \
  --library-dir /path/to/openmpi/lib \
  --library-dir /path/to/vtk/lib \
  --build-record /path/to/source-build/build.json \
  --output /tmp/heart-solid-run
```

Open `/tmp/heart-solid-run/index.html`. Drag to rotate, scroll to zoom and use
**Fit deformation** to magnify the displacement. The view overlays the original
and deformed boundary surfaces; the scale affects the drawing only. Both native
VTU outputs, the decoded displacements, input data, native XML, logs and hashed
execution record are retained. All output directories must be new.

The demo is a 1 cm cube with symmetry constraints and a 100 Pa outward traction.
It defaults to E=100,000 Pa and nu=0.3. `--young-modulus-pa` and `--traction-pa`
change the experiment; `--divisions` accepts 2, 4 or 8 for the cube. A
[pressure-cylinder shape](native-solid-cylinder.md) also accepts 16 and has a
separate non-affine refinement study with a retained original failure and
passing finer follow-up. The
[committed coarse case](../examples/native-solid/case.json) is another runnable
input. The cube is synthetic material, not a tissue model.

`--build-record` is optional. When supplied, it must match the executable hash
and the compiled-in source profile, and its exact bytes are retained. The
executable, native inputs, source mesh, case, log, report and output hashes are
recorded. Hash matching is not authentication or proof of runtime library
identity. Only run trusted native binaries and libraries.

## Supply a mesh and loads

The strict JSON format is illustrated by the committed example:

```json
{
  "schema": "heart-native-solid-case-v1",
  "mesh": "mesh.vtu",
  "coordinate_units": "m",
  "young_modulus_pa": 100000,
  "poisson_ratio": 0.3,
  "boundaries": [
    {
      "type": "zero_displacement",
      "faces": [[0, 3, 12]],
      "directions": [true, false, false]
    },
    {
      "type": "normal_traction",
      "faces": [[2, 5, 14]],
      "outward_pa": 100
    }
  ]
}
```

The short fragment shows field syntax, not a sufficiently constrained complete
model. `mesh` resolves relative to the case JSON. Coordinates must be declared
in metres. Each face is a triplet of **zero-based source point indices**.
The adapter admits boundary membership and reconstructs outward winding; it
does not infer anatomical labels from geometry. A triangle may belong to only
one group. Adjacent fixed groups can share nodes. Unspecified faces are free
surfaces with zero traction. All fixed values are zero. Positive `outward_pa`
pulls outward; negative values apply compression. The adapter converts this
sign to the solver's inward-pressure convention.

The adapter requires no unused vertices, a nonzero load and constraints that
remove all six rigid-body modes separately in every connected solid. Multiple
independent solids are supported under this check; no contact is introduced. Mesh admission checks
element and boundary topology, but does not certify nonadjacent intersections
or finite-element quality. There is no fixed vertex or tetrahedron count cap. Resource budgets include
100 MB mesh input, 250 MB decoded VTU arrays, 100 MB case JSON and 64 boundary
groups. Generated case JSON contains geometry-sized face lists; the separately
supplied material/selector setup remains limited to 16 MB. These budgets do not
prove performance at their maximum sizes. The new [anatomy preparation path](anatomy-solid.md) checks exact correspondence
for the existing MRI-derived mesh. Its actual native attempts fail their solver
limits and remain unaccepted; successful geometry admission is not a solve.

Material bounds are 1–1e12 Pa for E and -0.9–0.49 for nu. Traction magnitude is
nonzero and at most 1e10 Pa. Numerical range admission does not justify a physical
material choice or small-strain assumption. Units are caller-declared and are
not inferred from a file name. Native execution has one singleton MPI rank,
90 CPU seconds, 120 wall seconds, 8 GiB address space and 128 MiB per output
file. The explicit `--resource-profile anatomy` trial extends only CPU/wall
limits to 600/660 seconds. Optional `petsc-gamg` and `petsc-ilu` linear backends
are experimental and require a matching PETSc build record/library. A failed run retains an error receipt. A zero exit without valid results
is rejected.

Two massless pseudo-steps compute the static equilibrium; their time values
are not physical elapsed seconds. Native coordinates must equal the source
values or their exact Float32 conversion. Cell order and identities must match
the pinned solver's determinant-based local 0/1 permutation. No nearest-point
matching, interpolation or arbitrary cell permutation is used. The report uses
the retained original Float64 geometry and the corresponding native
displacement. Full stress recovery is omitted: the pinned linear-elasticity
path emitted zero `Stress` arrays in the first attempt. Native von Mises output
is retained but has not received a separate general accuracy acceptance.

The driver now supports `--cancel-file FILE` and uses util-linux `setpriv`
with a parent-death signal and identity guard. Cancellation kills/reaps the
native child; terminating the runner stops its native compute child.

The raw `case.json` retains its original mesh path; `source.vtu` is its copied
mesh. For a direct native replay, use the self-contained `native/solver.xml`
and `native/mesh.vtu` inputs with the same trusted solver/runtime.

## Acceptance observed here

The [prospective plan and retained failures](native-solid-plan.md) distinguish
the original strict encoding gates from the corrected deterministic mapping.
The [five-case record](evidence/native-solid-acceptance.json) passes all unchanged
displacement, independently reconstructed stress, energy and force gates:

| Control | Vertices / tetrahedra | Largest displacement component error |
| --- | --- | --- |
| 2 divisions | 27 / 48 | 6.78e-21 m |
| 4 divisions | 125 / 384 | 2.38e-20 m |
| 8 divisions | 729 / 3,072 | 4.92e-20 m |
| Doubled E | 125 / 384 | 1.53e-20 m |
| Reversed traction | 125 / 384 | 2.38e-20 m |

The independent NumPy audit reconstructs per-element stress from displacement,
integrates strain energy, checks free-node residuals and support reactions, and
compares both pseudo-steps. It uses no Heart or upstream mechanics assembly
code. Corrupted report/mesh/native inputs reject; a displacement-sign mutation
with an updated byte hash still fails the physical gates. The exact
[coarse native result](evidence/native-solid-result.vtu) is retained for inspection.

To rerun the complete matrix, use the development script
`scripts/run_native_solid_acceptance.py` with `--heart`, `--solver`,
`--runtime-prefix`, repeated `--library-dir`, `--build-record` and a new `--output`
directory. It requires NumPy for the independent audit. The feature itself does
not need Python. `scripts/test_native_solid_audit.py SUITE_DIRECTORY` checks
corrupted copies, and `node scripts/test_native_solid_report.js SUITE_DIRECTORY`
checks embedded data, links and interaction logic without rendering a browser.

Browser visual verification is pending: the connected browser policy blocked
opening local-file previews. Automated drawing/interaction checks do not replace
visual review. The initial feature's 43 Rust tests passed (one separate pipe test remains
opt-in), its Rust 1.88 check passes, and current-toolchain Clippy passes for
`hemo-sim` with `--no-deps`. A broader Clippy invocation stopped on an existing
dependency lint; Rust 1.88 Clippy also rejects existing newer lint names.

These affine controls reproduce a field representable on every tested mesh.
They do **not** establish a convergence order, dynamics, nonlinear tissue,
anatomical accuracy or medical reliability. Process receipts remain
`completed_unvalidated`; numerical acceptance belongs to the separate scoped
audit. A subsequent [non-affine pressure-cylinder study](native-solid-cylinder.md)
passes its finer n=4/8/16 gates; the original n=2/4/8 stress failure stays failed.
Next are finite-strain tissue acceptance, reviewed anatomical boundary
preparation and coupling to circulation/activation.

The optional [native exam API](exam-solid-api.md) now exposes geometry-linked
model preparation, bounded static-solid jobs, cancellation and private result
retrieval from owned exams. The same local commands provide its execution path;
full image-derived heart dynamics and independent clinical validation remain open.
