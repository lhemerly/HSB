# Local Linux research preview

This package combines the Rust exam API/workbench, imaging and simulation tools, native 0D/1D
solvers and the pinned mixed-LV inputs. It needs Linux x86-64, compatible
system C/C++ libraries and `prlimit` (util-linux). It was assembled on glibc
2.44; compatibility with older systems is unverified. The core installed commands need no Rust compiler or Python interpreter.
Optional pretrained reconstruction uses separately installed Python environments
and pinned model weights; the package supplies only the adapters, requirements
and configuration examples. Python also assembles and audits the development
artifact.

## Current verified local archive: v26

`heart-linux-x86_64-preview-v26.tar.gz` is 19,591,644 bytes, SHA-256
`eb5124025090dffe8f5f82c26d75c25789517e9485ced02eb6b129268dedfd8b`.
It includes passive finite-strain mechanics, [passive inertia](native-transient-solid.md),
[prescribed active ramps](native-active-solid.md) and repeating
[contraction/relaxation cycles](native-active-cycle.md) through the owned API.
Their setups, protocols and sixteen independent audit/support scripts are included.
Core mechanics remain Rust plus separately installed svMultiPhysics. Optional
development checks need NumPy; nonlinear cycle references also need SciPy.
Reconstruction environments/weights, TetGen and the native 3D runtime stay external.

The [build receipt](evidence/linux-preview-v26-build.json) verifies all 4,514
available source files against commit
[`1e02f20`](https://github.com/lhemerly/heart/commit/1e02f20aa95b7808f58b9b7219fd8de30d1957f5),
including after build, archive verification and the packaged API control. The
27 unavailable historical evidence files are explicitly omitted; the unrelated
local RCR example edit is preserved and excluded.

[Archive verification](evidence/linux-preview-v26-verification.json) passes all
850 packaged-file checksums, relocation to a path with spaces, API/OpenAPI and
launcher checks, imaging, native circulation and 45 packaged numerical controls:
12 passive static, eight passive transient, 17 active ramp/spatial/temporal and
eight nonlinear periodic-cycle controls. The
[packaged cycle API control](evidence/linux-preview-v26-cycle-api.json) uses the
relocated runner, serves six motion frames and passes independent 12-step force,
inertia, fiber and kinematic checks. A later
[restart probe](evidence/native-model-and-run-restart.json) verifies all eight
model and thirteen run artifacts after reopening without a native runtime,
including foreign-owner rejection; the application code is unchanged.

This is a local research archive. Network-listener/browser acceptance, public
binary publication, broader platform portability, patient calibration, GPU and
medical validation remain open. A separate
[full one-second MRI cycle](evidence/native-active-cycle-mr-api.json) now passes
100-step numerical/API checks with a source-built runner. A
[short proposed-fiber MRI control](evidence/native-proposed-fiber-mr-api.json)
uses the relocated v26 runner and passes independent checks plus all 17 model/run
artifact downloads after restart. The new development fiber-audit scripts and
protocols are source additions after v26; external lifeX is not bundled.
The archive's immutable README captures the assembly stage; these source receipts
record later acceptance without changing its bytes or checksum.

## Previous verified local archive: v25

`heart-linux-x86_64-preview-v25-r2.tar.gz` is 19,468,455 bytes, SHA-256
`5aa24ef880c242d0c831f91b2af570074864e9a1ca996d4084474dd031a4d2ab`.
It includes the reconstruction API and explicit
[passive neo-Hookean/ST91 mechanics](native-passive-solid.md), the CT follower-pressure
setup, and eight independent auditor/support scripts. Model environments/weights,
TetGen and svMultiPhysics remain external installations. Development checks require
NumPy; core model preparation and execution remain Rust plus the native solver.

The application source is commit
[`946deb3`](https://github.com/lhemerly/heart/commit/946deb3cb85b2205985d8fbfe48b9f8e22f3ac1e),
with the packaging dependency fix in
[`64e7f44`](https://github.com/lhemerly/heart/commit/64e7f4417eae3d47ae9fe807ebe717bb9c4e59c6).
The [build receipt](evidence/linux-preview-v25-build.json) verifies all 4,471
included source files against their Git tree before/after building and after the
CT protocol. The same 27 unavailable historical documentation artifacts are
explicitly omitted; the unrelated local RCR example edit is preserved and excluded.

[Archive verification](evidence/linux-preview-v25-verification.json) passes all
812 packaged-file identities, relocation to a path with spaces, the three-profile
API contract, launcher forwarding, imaging, native circulation and all 12 packaged
nonlinear analytical controls. The first candidate's missing transitive audit
dependency and the verifier's bytecode-write failure are retained; the corrected
archive passes exact inventory checks without relaxing them.

The [packaged nonlinear CT protocol](evidence/linux-preview-v25-ct-native-api.json)
completes through the published-source API router/store with the relocated
`hemo-sim`: 189,596 vertices, 763,223 tetrahedra and 1,000 Pa follower pressure.
The CPU native solve takes 157.47 seconds. Independent finite-strain equilibrium
and exact interface checks pass, as do all 67 artifact downloads (508,517,217
bytes) after API restart. The test resumes a previously verified CT reconstruction
and immutable correction; inference is not rerun. It is an API-library test,
with no listening-server or browser claim.

This static numerical control uses arbitrary material, artificial supports and an
asserted stress-free reference. Patient calibration, anatomical mesh convergence,
full dynamics, verified GPU execution and medical validation remain open. The
archive is local research delivery; public binary publication and broader platform
compatibility remain unverified. Its immutable README captures the assembly
source stage; these receipts record completed v25 acceptance.

## Previous local archive: v24

`heart-linux-x86_64-preview-v24.tar.gz` is 19,434,051 bytes, SHA-256
`821770b9a00b44828a89a687a85ad23bb25d609860645155d794d514798f0a84`.
Its application source is commit
[`650fedf2b2a3a019c4db52f4191cd23096bb3c0e`](https://github.com/lhemerly/heart/commit/650fedf2b2a3a019c4db52f4191cd23096bb3c0e).
The [build receipt](evidence/linux-preview-v24-build.json) checks 4,459 included
source files against that Git tree before/after building and after the packaged
CT protocol. The 27 unavailable historical documentation artifacts are explicitly
omitted; the unrelated local RCR example edit is preserved and excluded.

[Archive verification](evidence/linux-preview-v24-verification.json) passes all
799 packaged files, all ten optional reconstruction adapter/configuration files,
the three-profile API contract, launcher forwarding, imaging and native
circulation controls. The [packaged CT protocol](evidence/linux-preview-v24-ct-native-api.json)
uses the relocated `hemo-sim` through the published-source API router/store with
external TetGen and svMultiPhysics/PETSc: 763,223-tetrahedron myocardium meshing,
model preparation, static unit-load execution, both independent audits and 67
artifact downloads after restart pass. It resumes a previously verified CT upload
and immutable pretrained correction; inference is not rerun in that package
protocol. It is not a network-listening API-process or browser test.

This is a local research archive, not a public binary release or a clinically
validated product. Optional model environments, weights and the native 3D runtime
remain separately installed. The packaged README captures the assembly source
stage; these source receipts record the completed archive acceptance checks.

From the extracted directory, choose output paths that do not exist:

```sh
sha256sum --check SHA256SUMS
./heart dicom-demo /tmp/heart-image.html
./heart circulation-demo /tmp/heart-circulation
```

Open the generated image HTML or circulation `index.html`. The image is
synthetic. The circulation workflow runs separate native 0D and 1D examples,
compares a resistance change and exports cycle, balance and endpoint plots.
Units and physiological parameters remain unverified. Browser appearance and
broader platform compatibility remain open.

## Start the backend API

The refreshed package includes `hemo-api` and its embedded workbench, cine
selection and supplied-interface controls. Use private storage outside the
extracted package and configure an operator-provided bearer token and owner UUID:

```sh
export HEMO_API_TOKEN=YOUR_PRIVATE_TOKEN_OF_AT_LEAST_32_CHARACTERS
export HEMO_OWNER_ID=YOUR_OWNER_UUID
export HEMO_DATA_DIRECTORY=/private/heart-service
./heart api
```

The API binds to `http://127.0.0.1:3000` by default. Configure the separate
visualizer to use that API and token. `HEMO_BIND_ADDRESS` can select another
address. `./heart workbench` remains a legacy alias for the same host and its
research demonstration UI. The launcher requires the
three explicit configuration values; credentials and storage are not bundled.
For native static-solid jobs, set `HEMO_EXAM_NATIVE_CONFIG` to your external
runtime JSON and point its `runner` to this package's `bin/hemo-sim`. See
[the exam API](exam-api.md), [workbench](workbench.md) and
[native host setup](exam-solid-api.md). The [reconstruction workflow](exam-reconstruction-api.md) can supply automatic
labels; [meshing jobs](exam-meshing-api.md) can generate matching volumes.
Materials, supports and loads remain explicit reviewed inputs. No patient images,
model weights or third-party inference installations are bundled.

`./heart hemo-api --help`, `--version` and `--print-openapi` work without
credentials, storage or a listener. The printed contract must match the packaged
`docs/openapi.json`. `./heart hemo-api` also exposes the existing direct host.
Server/network and browser acceptance are separate from package metadata,
launcher and command-line checks; they remain unverified in this restricted host.

Source builds also support `HEMO_EXAM_MESH_CONFIG` for the independent
[owned meshing API](exam-meshing-api.md), with `runner` and `mesher` paths in its
host JSON. The v23 archive includes this meshing integration; v22 predates it.
Current source additionally supports these separately installed workers:

| Host variable | Profile and packaged adapter |
| --- | --- |
| `HEMO_EXAM_RECONSTRUCTION_CONFIG` | CT; `integrations/totalsegmentator/` |
| `HEMO_EXAM_MR_RECONSTRUCTION_CONFIG` | Short-axis cine MR; `integrations/nnunet_acdc/` |
| `HEMO_EXAM_MR_WHOLE_RECONSTRUCTION_CONFIG` | Seven-region 3D MR; `integrations/linflonet/` |

The adapter requirements and available runtime examples are packaged from the
verified source. Install the vendor environments and exact weights separately
under their terms, and set paths to this extracted package. These optional
environments are distinct from the Rust API. Their CPU/GPU device setting must
match the operator's verified installation. The earlier v23 archive predates automatic reconstruction. The v24 archive
includes the updated API and adapter files; its local acceptance is recorded
above. The [corrected CT static API control](automatic-ct-simulation-api.md)
provides a concrete explicit setup and records the current source evidence.

For anatomy meshing, use `./heart hemo-sim mesh-anatomy --help` and install
TetGen separately; see [the meshing command](anatomy-meshing.md). The resulting
exact-boundary VTU feeds the existing explicit model-preparation command.

For supplied CT/MR series, run `./heart hemo-viewer --help`. The standalone
Rust commands remain available through `./heart hemo-sim` and
`./heart hemo-viewer`; their individual documentation and admission limits apply.

## Active-LV contraction with an installed backend

Install the pinned svMultiPhysics build, OpenMPI runtime and VTK separately;
see `docs/svmultiphysics-source-build.md`. Configure their existing paths:

```sh
export HEART_3D_BUILD=/path/to/native-build
export HEART_MPI_PREFIX=/path/to/openmpi
export HEART_VTK_PREFIX=/path/to/vtk
./heart contract-lv /tmp/heart-contraction
```

The launcher selects the mixed displacement–pressure formulation and corrected
published-equation loads. It runs one second, retains all native steps and
creates twenty deformation frames, cavity volumes, a pressure–volume plot and
CSV/JSON exports. Run `./heart contract-lv --help` for experiment controls.

The earlier complete development case has 1.68%/2.15% displacement-trace errors
against eight independent solver groups and 1.089/0.784 mm maximum differences.
The original 0.5 mm maximum-error gate fails. The complete Rust/native run is now independently checked through all 200
steps and its twenty-frame report; see the source checkout evidence. These are two synthetic-LV probes; independent stress/volume,
patient-specific predictions and full-heart medical validation remain open.
The supplied loading is deliberately nonphysiological.

## Artifact and dependency scope

`release-manifest.json` identifies binaries, the supplied source-base commit,
toolchain, host and dependency notice inventory. `SHA256SUMS` covers every
other packaged file. Hashes establish identity, not authenticated builds or
physical accuracy. Outputs have their own run records and numerical checks.

The workspace declares Apache-2.0; its standard text is in `LICENSE`.
Dependency declarations, available license texts, READMEs and embedded source
notices are retained under `NOTICES/`. Some Rust crate archives omit separate
license texts; the inventory lists them explicitly. A complete redistribution
review and public binary release remain pending. This is a local reviewable
research artifact.

The native 3D executable and its runtime are external. In the tested source
tree, internal METIS/ParMETIS license texts prohibit redistribution without
prior approval; the bundled TetGen source also has separate terms. Do not
infer distribution permission for those dependencies from svMultiPhysics's
top-level BSD license. The backend must be obtained and used under its own terms.

GPU execution is unfinished. Optional PETSc CPU profiles require the matching
separately installed native build and recorded libraries. Those binaries/runtime
are not included, and OpenCL compilation alone does not verify GPU execution.
This preview has no clinical application acceptance and must not be used for
diagnosis or treatment.

## Assemble from the workspace

The development builder rebuilds all three Rust binaries offline and requires the
observed 0D/1D binary hashes, their adjacent interface library and notice texts:

```sh
python3 scripts/build_linux_preview.py \
  --native-dir /path/to/recorded-0d-1d-runtime \
  --source-base-commit FULL_APPLICATION_COMMIT \
  --output /tmp/new-heart-linux-preview
```

It writes the package directory and a sibling `.tar.gz`; both destinations must
be new. Assembly does not run or validate a simulation. Verify an extracted copy
from another directory before describing that package as locally runnable.
An isolated runtime snapshot can be supplied with `--source-root`; a checked
file/Git-tree receipt supplied through `--source-verification` is retained and
its file hashes are checked before and after building. `--target-dir` allows a
shared Cargo cache outside the immutable source snapshot. Without that receipt,
the supplied source-base commit remains an assertion.

```sh
python3 scripts/verify_linux_preview.py \
  /tmp/new-heart-linux-preview.tar.gz /tmp/new-preview-verification
```

The earlier local `heart-linux-x86_64-preview-v23.tar.gz` is 19,137,117 bytes,
SHA-256 `236b22fa3b56ce0a5907f97d08311f730a9b7d71cd1c1aa3e2cca2409854b701`.
Its application source is commit `b964ef3b471ff44ec102dd5132e24a9ef62b8022`;
the included source receipt checks 4,427 files against that Git tree and rechecks
them before and after compilation. An unrelated local example change was
preserved in the working checkout and excluded from the build snapshot.

The [v23 verification record](evidence/linux-preview-owned-meshing-verification.json)
covers all 781 packaged files, extraction to a path containing spaces, meshing
command availability, API metadata/OpenAPI agreement, launcher environment forwarding, native six-stage
circulation, 47 result artifacts, independent cycle/balance checks and all 3,618
plotted 1D values. Synthetic image generation, overwrite refusal and modified
checksum rejection also pass. The server/network and browser paths are not
accepted by those command-line checks; both remain unverified here.

The [v23 packaged-runner protocol](evidence/linux-preview-owned-meshing-protocol.json)
runs the actual client and API library from the published source over owned stdio
transport. It uses the relocated packaged runner, external TetGen and external
svMultiPhysics: generated mesh, direct model consumption, model preservation
after mesh deletion and a native static trial pass. The independent balance audit
passes on its 14-node/19-tetrahedron synthetic case. This is not an API-process
network listener or browser-rendering check. The public-human generated-mesh
API/native control remains recorded separately in the feature receipt.

The earlier v22 [packaged meshing control](evidence/linux-preview-anatomy-meshing-control.json)
uses a separately installed TetGen on the public-human expert-contour surface.
The command finishes in 4.48 seconds including conversion/admission, regenerating
the exact 33,349-vertex/117,008-tetrahedron VTU and pressure case from the earlier
manual workflow. Independent geometric checks pass; the legacy smaller preview
size gate remains failed while the established anatomy limits pass.

The launcher forwarding checks use stubs and make no native 3D execution claim.
The earlier v21 [packaged-executable control](evidence/linux-preview-api-human-control.json)
ran this identical case with the external svMultiPhysics/PETSc installation:
1 Pa interface pressure and assumed material/support, 82 seconds, and unchanged
independent force/energy checks passing. Both native result files match the
earlier source-run control byte for byte. The native 3D solver was not rerun for
v22's identical-case meshing check; v23's synthetic native check is described
separately above. This is a linear unit-load experiment, with
no physiological or anatomical acceptance. Package checks do not establish
portability, patient prediction or medical acceptance. The packaged README
describes its pre-verification source stage; this source document and receipts
record the completed archive checks.

The older v22 archive is 18,957,103 bytes, SHA-256
`a6ab3ad34434a08162b9ecbda2fd9609e2de85cb3958c4f3b6c84912e594154c`.
Its [780-file verification](evidence/linux-preview-anatomy-meshing-verification.json)
covers the meshing CLI and predates the owned meshing API/workbench integration.

The older v21 archive is 18,931,180 bytes, SHA-256
`7014cbef993a33a472b29e2a7c2b2b43bf6829db902f217055bcefa783e19529`.
Its [779-file verification](evidence/linux-preview-api-verification.json)
covers the API/workbench, cine and supplied interfaces, and predates the meshing command.

The older v18 archive is 13,700,037 bytes, SHA-256
`25555c8a1561aa6a35afad1fbf0366091b55ccdd04e8856e28d368cfe973c014`.
Its [historical record](evidence/linux-preview-verification.json) covers 451
files and predates the exam API/workbench, cine and supplied-interface features.

The [native dependency record](evidence/native-3d-package-dependency-review.json)
binds the exact retained license files and build flags behind the decision to
keep the native 3D installation external. No public release has been published.
