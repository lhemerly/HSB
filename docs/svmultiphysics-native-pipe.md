# Native external 3D pipe execution

On November 1, 2026, the official-image PETSc-build svMultiPhysics executable completed the pinned public five-step fluid–structure pipe case locally. A Rust command reproduces the native launch and retains its inputs, log and output identity. **That image-based comparison fails**, as retained below. A subsequent [source-matched build](svmultiphysics-source-build.md) passes the unchanged field and output-time gates. This accepts one bounded regression, not a general 3D engine or patient model.

## What changed in the launch

The earlier local launch failed before reading a case and reported missing plugins and help paths rooted at `/openmpi`, in addition to socket errors. The extracted installation resides elsewhere. Setting `OPAL_PREFIX`, `PMIX_PREFIX` and `PRTE_PREFIX` to its actual prefix allowed singleton MPI initialization and case reading. [OpenPMIx documents prefix relocation](https://docs.openpmix.org/en/latest/installing-pmix/installation-location.html#relocating-a-pmix-installation); [OpenMPI source](https://github.com/open-mpi/ompi/blob/main/ompi/runtime/ompi_mpi_init.c) also describes relocating internal PMIx through `OPAL_PREFIX`.

With a cleared subprocess environment, a subsequent attempt failed because this sandbox's user lookup could not find a home directory. Preserving the caller's existing `HOME` fixed that separate initialization requirement. The runtime still prints two denied-socket warnings, but the observed single-rank run proceeds. This does not establish multi-rank execution or network availability, and no sandbox or transport restriction was changed. The historical failure receipt remains valid for its original attempt; it is no longer evidence that a native run is impossible here.

## Rust command

Build `cargo build --release -p hemo-sim --locked`, then use a trusted native executable, trusted compatible MPI/runtime libraries and the previously downloaded [pinned case bundle](svmultiphysics-offline-bundle.md):

```sh
target/release/hemo-sim run-3d-pipe \
  --solver /path/to/build-petsc/svMultiPhysics-build/bin/svmultiphysics \
  --case-dir /path/to/heart-svmultiphysics-pipe-bundle-v3/case \
  --runtime-prefix /path/to/openmpi \
  --library-dir /path/to/openmpi/lib \
  --library-dir /path/to/petsc/lib \
  --output /tmp/heart-native-pipe
```

For a verified-profile source build, append `--build-record /path/to/source-build/build.json`. Its binary digest and source-manifest identity must match; the exact record is retained alongside the run. The separate comparator can bind those records using `--run-receipt /path/to/run/execution.json` from a full checkout. Records and hashes are not authentication, and field/time acceptance remains a separate check.

Library directories must exist; at most eight distinct directories are accepted. Additional required system libraries must already be available. In the tested extracted installation, LAPACK/BLAS resolve through the host system; the `lapack` extraction is a directory of libraries, not a directory containing `lib/`. Runtime compatibility on other hosts remains unverified. Native code runs with the caller's privileges; only use trusted binaries and libraries.

The command accepts only the exact eleven input files and reference hashed by the built-in [manifest](evidence/svmultiphysics-pipe-reference.json), at upstream input revision `100b5ac4ea54e501e7750efb669339c63963fc14`. Every admitted file is copied into a fresh private `case/` directory and rechecked after the solve. Extra files in the supplied source directory are not copied or admitted. The original XML and physics are unchanged. It runs one direct singleton MPI process, with 90 CPU seconds, 120 wall seconds, 8 GiB address space and 128 MiB per-file limits. The larger address-space and executable-size bounds are separate from the 0D runner; the official statically VTK-linked executable is about 106 MB. The wrapper itself needs no Python.

`execution.json` records `running`, then `failed` or **`completed_unvalidated`**. Completion requires a successful process, unchanged pinned inputs and a nonempty bounded `case/1-procs/result_005.vtu`; it does not decode or accept the fields. The receipt retains executable, manifest, input-derived and output identities, runtime paths and limits. It does not establish the source revision of the executable or all dynamically loaded library identities. Inputs, logs and partial outputs remain after failure. Existing destinations are refused. An interruption can leave a `running` record, which is not completion.

The independent comparator remains a separate research verification tool requiring Python and NumPy:

```sh
python3 scripts/compare_svmultiphysics_upstream_run.py \
  /tmp/heart-native-pipe/case/result_005.vtu \
  /tmp/heart-native-pipe/case/1-procs/result_005.vtu \
  /tmp/heart-native-pipe/comparison.json
```

For the observed run this command returns **1**. Preserve and inspect that failure. Do not insert output time metadata or relax tolerances to make it pass.

## Observed comparison and stopping control

The Rust launch and initial relocated native launch produced exactly equal pressure, velocity and displacement arrays. Both contain 2,541 points and 1,920 hexahedra. Coordinates, connectivity, cell types and domain/mesh labels match the stored upstream reference exactly. The original input is five steps of `1e-4`; the log contains both coupled equations through step five. No `TimeValue` field metadata is present in the output.

The upstream test's unchanged absolute-plus-relative limits produce:

| Field | Absolute and relative tolerance | Maximum absolute error | RMS absolute error | Failed components |
| --- | --- | --- | --- | --- |
| Displacement | `1e-10` | `4.76390e-9` | `4.45723e-10` | 1,125 / 7,623 |
| Pressure | `1e-6` | `0.189167` | `0.0252245` | 1,434 / 2,541 |
| Velocity | `1e-7` | `1.14266e-4` | `1.00002e-5` | 2,514 / 7,623 |

These are unverified source units. Pressure differences have standard deviation about `0.02520` and mean about `-0.001163`, so this field discrepancy is not only a constant pressure offset. This is a diagnostic observation, not a pressure-reference correction.

A separate control was declared before execution: retain all geometry and physical settings, tighten all four equation/linear tolerances from `1e-12` to `1e-14`, increase both nonlinear iteration caps from 7 to 12, and apply the original reference gates. It completed, but had the same failed-component counts and essentially unchanged reference errors. That scoped observation makes further stopping-tolerance tuning a poor next step; it does not prove a general error source. This is a modified-input control, not the original regression. Neither it nor the original run passes the output-time gate.

The official image manifest and executable hashes are known, but their source commit is not. This led to the subsequent [source-matched build](svmultiphysics-source-build.md), which passes the unchanged reference and output-time gates. The image-based failure above remains failed; compiler, dependency and source-version changes were not isolated. Refinement/conservation checks, a matched Heart comparison and medical validation remain open. No mechanics was run on the MRI-derived mesh.

The [aggregate record](evidence/svmultiphysics-native-pipe.json) retains original/control errors, runtime and implementation identities and the failed acceptance state. An exact raw result is retained as [base64-encoded VTU](evidence/svmultiphysics-native-pipe-result.vtu.base64), with its digest in the record; decode it with `base64 --decode` before independent comparison. It is an idealized public pipe computation, not patient data. The upstream [BSD-3-Clause license](https://github.com/SimVascular/svMultiPhysics/blob/100b5ac4ea54e501e7750efb669339c63963fc14/LICENSE.txt) applies to upstream materials.

Focused tests reject same-length corrupted input and length changes. An opt-in Rust integration test uses the downloaded public case and `/usr/bin/true` as an explicitly fake solver: zero exit without output is rejected, changed input is rejected before output creation, and an existing destination is refused. Run it with `HEART_SVMP_PIPE_CASE` set to an **absolute** case path:

```sh
HEART_SVMP_PIPE_CASE=/absolute/path/to/case \
  cargo test -p hemo-sim --test svmp_pipe --locked -- --ignored
```

The fake-solver test is software evidence only. The actual native run is separate execution evidence; its benchmark acceptance remains failed.
