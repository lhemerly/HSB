# Native passive left-ventricle example

`hemo-sim run-3d-lv` executes the bundled, source-pinned svMultiPhysics passive
NeoHookean left-ventricle example and creates an offline deformation view.
Rust handles input admission, native launch, output decoding and presentation.
Python is not required at runtime. This command reuses the existing native
launch behind the FSI pipe runner.

The delivered input is one **fixed idealized LV benchmark**, with 618 vertices
and 1,977 tetrahedra. It is not an importer for arbitrary nonlinear patient
models. Its five startup steps cover 0.05 s of the one-second pressure ramp;
it does not reach full inflation or a cardiac cycle. A separate
[one-second inflation command](lv-inflation.md) now provides pressure/stiffness
experiments; its temporal studies fail and remain unaccepted. General nonlinear tissue,
anatomical workflows and medical validation remain open.

## Run it

Build Heart and provide a trusted compatible native solver/runtime. The tested
[source build](svmultiphysics-source-build.md) uses pinned svMultiPhysics and
VTK sources. The small public input/reference files and full upstream BSD license
are included in [the example directory](../examples/svmultiphysics-lv/README.md).

```sh
cargo build --release -p hemo-sim --locked

target/release/hemo-sim run-3d-lv \
  --solver /path/to/svmultiphysics \
  --case-dir examples/svmultiphysics-lv \
  --runtime-prefix /path/to/openmpi \
  --library-dir /path/to/openmpi/lib \
  --library-dir /path/to/vtk/lib \
  --build-record /path/to/source-build/build.json \
  --output /tmp/heart-lv-run
```

Open `/tmp/heart-lv-run/index.html`. Select a frame or use Play/Pause, drag to
rotate, scroll to zoom and use Fit deformation to magnify the change. The page
shows the original/deformed surfaces, scheduled pressure and time, displacement
in metres and reconstructed element-Jacobian range. Drawing magnification does
not change the simulation. Full native outputs and inputs remain available.
Browser appearance remains unverified; automated checks cover the actual
embedded data and interaction logic.

The output destination must be new. Every case input and the reference must
match the compiled-in [manifest](evidence/svmultiphysics-lv-reference.json).
Edited pressure/material files are rejected. The optional build record must
match the pinned source profile and executable hash; records and hashes are not
authentication or proof of runtime library identity. Only use trusted native
binaries and libraries. Execution uses one singleton MPI rank, 90 CPU seconds,
120 wall seconds, 8 GiB address space and 128 MiB per output file. A failed run
retains an error receipt; zero exit without a valid result is rejected.

## Model and units

The upstream case at
[`100b5ac4`](https://github.com/SimVascular/svMultiPhysics/tree/100b5ac4ea54e501e7750efb669339c63963fc14/tests/cases/struct/LV_NeoHookean_passive)
uses isotropic NeoHookean material with ST91 volumetric penalty, a fixed base
and follower pressure on the endocardium. Its E=1e5 dyne/cm², density=1 g/cm³
and nu=0.483333 are retained; the first two equal 10,000 Pa and 1,000 kg/m³.
The endocardial pressure reaches 1e4 dyne/cm² (1,000 Pa) at one second. This
five-step run reaches 500 dyne/cm² (50 Pa) at 0.05 s.

The simulation uses CGS, while this source's VTK writer divides coordinates
and displacement by the mesh scale of 100. Its output conventions are mixed:

| Output | Raw units | Conversion to SI |
| --- | --- | --- |
| Coordinates, displacement | m | unchanged |
| Velocity | cm/s | multiply by 0.01 for m/s |
| Stress, Cauchy stress, von Mises stress | dyne/cm² | multiply by 0.1 for Pa |
| Strain, Jacobian, deformation gradient | dimensionless | unchanged |

These mappings come from the pinned XML and writer, not from guessing units
from field names. The reference comparator uses the unchanged raw fields. The
viewer displays coordinates/displacement in metres and declared material/load
values in SI. It does not present a calibrated tissue model.

## Observed reproduction

The [plan](svmultiphysics-lv-plan.md) preserves the upstream absolute-plus-relative
limits and exact geometry/order. The native run passes **all eight field gates,
zero failures in 21,630 components**, and the unchanged 0.05 s time gate:

| Field | Absolute and relative limit | Maximum absolute difference |
| --- | --- | --- |
| Cauchy_stress | 1e-4 | 4.31e-10 |
| Def_grad | 1e-10 | 1.78e-15 |
| Displacement | 1e-10 | 7.34e-18 |
| Jacobian | 1e-10 | 1.56e-15 |
| Stress | 1e-4 | 4.34e-10 |
| Strain | 1e-10 | 3.46e-16 |
| Velocity | 1e-7 | 3.29e-13 |
| VonMises_stress | 1e-3 | 2.87e-11 |

Differences use the raw units above. Independently reconstructed final P1
element Jacobians range from 0.996543 to 1.005870 and remain positive on every
saved frame. This is a geometric sanity check; it does not independently
validate native constitutive stresses or force balance. Exact coordinates,
connectivity, cell order/types, all five frame times and every displayed
displacement value are independently checked. The
[evidence record](evidence/svmultiphysics-lv-native.json) binds the inputs,
source/build/run records, log, report and [exact native final VTU](evidence/svmultiphysics-lv-native-result.vtu).

To run the optional independent audit after native execution, install NumPy:

```sh
python3 scripts/compare_svmultiphysics_lv.py \
  examples/svmultiphysics-lv/result_005.vtu \
  /tmp/heart-lv-run/case/1-procs/result_005.vtu \
  /tmp/heart-lv-comparison.json \
  --run-receipt /tmp/heart-lv-run/execution.json
```

The audit output path must be new. A native process receipt remains
`completed_unvalidated`; the separate comparison reports scoped numerical
acceptance. Tests reject changed reference/geometry/displacement, missing or
wrong time, inverted deformation, corrupted provenance and displayed values
changed even with rebound report hashes. The shared pipe comparator and its
retained source-context controls continue to pass.

This supports the decision to integrate the mature native solver for nonlinear
heart mechanics. It is one startup regression on idealized geometry. The full prescribed ramp
is now executable through the separate experiment command. Spatial/time
acceptance, anisotropic/active tissue, circulation coupling and reviewed
image-derived models remain open. Independent medical
validation and matched patient data remain separate requirements.

The separate [native LV/circulation coupling command](lv-coupling.md) reuses the same idealized mesh with the upstream svZeroDSolver interface. Its three-step startup passes scoped reference and interface checks; full cycles and general coupled accuracy remain pending.
