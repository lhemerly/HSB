# Local Linux research preview

This package combines the Rust imaging and simulation tools, native 0D/1D
solvers and the pinned mixed-LV inputs. It needs Linux x86-64, compatible
system C/C++ libraries and `prlimit` (util-linux). It was assembled on glibc
2.44; compatibility with older systems is unverified. The installed commands
need no Rust compiler or Python interpreter. Python is used only to assemble
and audit the development artifact.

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

GPU execution is unfinished. The PETSc/OpenCL development build and CPU
startup check are separate from this package's FSILS-based Rust command.
This preview has no clinical application acceptance and must not be used for
diagnosis or treatment.

## Assemble from the workspace

The development builder rebuilds the two Rust binaries offline and requires the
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

```sh
python3 scripts/verify_linux_preview.py \
  /tmp/new-heart-linux-preview.tar.gz /tmp/new-preview-verification
```

The observed local `heart-linux-x86_64-preview-v18.tar.gz` is 13,700,037 bytes,
SHA-256 `25555c8a1561aa6a35afad1fbf0366091b55ccdd04e8856e28d368cfe973c014`.
The [verification record](evidence/linux-preview-verification.json) covers all
451 packaged files, extraction to a path containing spaces, native six-stage
circulation, 47 result artifacts, independent cycle/balance checks and all
3,618 plotted 1D values. Synthetic image generation, overwrite refusal,
changed-checksum rejection and 3D argument forwarding also pass. The argument
test uses a stub and makes no 3D simulation claim. Browser appearance and
cross-platform compatibility remain unverified.

The [native dependency record](evidence/native-3d-package-dependency-review.json)
binds the exact retained license files and build flags behind the decision to
keep the native 3D installation external. No public release has been published.
