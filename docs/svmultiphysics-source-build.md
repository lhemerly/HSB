# Pinned native solver build

The [first native pipe run](svmultiphysics-native-pipe.md) used an official-image executable with an unverified source revision and failed its reference field and output-time gates. This workflow builds the exact upstream input revision, retaining the old result as a failed experiment. Source identity and build completion do not by themselves establish simulation accuracy or clinical validity.

The local VTK SDK and source-matched solver have compiled successfully. Their
selected sources still match every pinned blob. Two local runs of the unchanged
five-step pipe pass the original geometry, displacement, pressure, velocity and
output-time gates. The [result record](evidence/svmultiphysics-source-pipe.json)
and [raw VTU](evidence/svmultiphysics-source-pipe-result.vtu) retain this bounded
regression evidence. The earlier preparation record is a historical checkpoint.

## Source and dependency identity

The [solver source manifest](evidence/svmultiphysics-build-source-manifest.json) selects 1,097 upstream blobs (17,770,875 bytes) at svMultiPhysics commit `100b5ac4ea54e501e7750efb669339c63963fc14`. It covers root files and the complete `Code`, `Externals`, `Distribution` and `Licenses` trees; the unrelated test-data and documentation trees are not included. Linux configuration explicitly disables Doxygen, unit tests and coverage.

The [VTK source manifest](evidence/vtk-build-source-manifest.json) selects 2,321 blobs (24,679,912 bytes) at Kitware/VTK commit `4f02ae83179c6a1542ac3c335c73dea976578c63`, release 9.3.1. It covers the top-level build files, CMake helpers and the required dependency closure for `CommonCore`, `CommonDataModel`, `CommonMisc`, `FiltersGeometry` and `IOXML`. Testing/example directories are excluded. Four disabled-module declarations are included so the upstream module scanner can recognize and reject them. This is a limited SDK build, not the complete VTK product.

The connected GitHub reader supplied the source bytes; an independent local check matched every selected file's length and Git blob SHA-1. Five legacy Microsoft MPI files were transcoded by the text reader; reversing their Latin-1 comment encoding recovered exactly the original Git blob identities before they were admitted. The upstream source files are unchanged. These are public software sources, not patient data.

The offline verifier reads all selected files before copying anything. It rejects mismatches, duplicate/escaping paths and unsupported modes, then copies only verified listed files into a fresh private directory. Unlisted CMake/source files never enter that build tree. Hashes and manifests record identity; they are not authenticated software signatures or a security sandbox.

## Build

The development helper needs Linux, Python 3.9+, CMake, GNU Make, a C/C++ compiler, `nice`, `timeout`, a trusted OpenMPI installation and BLAS/LAPACK development libraries. Python is used for build orchestration and source verification; the resulting native solver and Rust run command require no Python interpreter. Both source trees must already be available, for example from fresh upstream checkouts at the exact revisions above. The helper makes no network requests and performs no system-wide installation.

With a trusted existing VTK development installation:

```sh
python3 scripts/build_svmultiphysics_pinned.py \
  /path/to/svMultiPhysics-source \
  /path/to/openmpi \
  /private/path/new-source-build \
  --vtk-prefix /path/to/vtk-install --jobs 3
```

To build the pinned limited VTK SDK first, use `--vtk-source /path/to/VTK-source` instead of `--vtk-prefix`. The source manifests match a complete checkout too: only the listed files are copied. The output must be new. Each build stage has a default 1,800-second wall limit, with separate 120-second configure/install limits. The job count defaults to three and is bounded to eight. Build processes run at a lower scheduling priority; `build.json` records commands, timing, exit codes, compiler/tool versions and limits. These are build resource controls, not a sandbox for arbitrary source code.

The VTK profile builds shared libraries with tests, wrapping, rendering, logging and remote modules disabled and sequential SMP. `VTK_GIT_DESCRIBE=v9.3.1` supplies the verified release identity for a source export without Git metadata. `CMAKE_POLICY_VERSION_MINIMUM=3.5` allows the older dependency CMake files to configure with the observed CMake 4.4 tool. These are configuration choices; they do not edit the upstream sources.

The solver builds directly from its verified `Code` directory in Release mode, using its existing FSILS backend. PETSc, Trilinos, coverage, unit tests and Doxygen are disabled. The pinned pipe already requests FSILS; its physical model and solver XML remain unchanged. This build does not reproduce the upstream CI's complete test matrix or its coverage instrumentation.

`build.json` marks the attempt `completed` only after compilation succeeds, the executable exists, and the copied solver sources are reverified. It records the binary SHA-256 and CMake-cache identity. Failures retain their stage log and receipt. An interrupted build can leave an in-progress stage; it is not completion. For a supplied VTK prefix, its source is a caller assertion; the optional source-build path additionally verifies the pinned VTK files before and after its build. OpenMPI and host BLAS/LAPACK provenance still require separate records. Embedded build dates, toolchains and dependencies can change binary hashes; this is a reproducible source/configuration protocol, not a claim of identical binaries across hosts.

## Run and compare

After a successful build, use the existing [Rust native pipe runner](svmultiphysics-native-pipe.md), supplying the new executable, its VTK library directory and the matching MPI library directory. Add `--build-record /private/path/new-source-build/build.json` to bind the run to that build record. The Rust command checks the expected source-manifest identity, before/after source counts, completed status and executable digest before creating the run directory, then retains the exact record as `build-record.json`. These checks match records and bytes; they do not authenticate a record supplied by another party.

Keep each run and comparison in a new destination. Run the independent comparator with the **unchanged** stored-reference field tolerances and required output-time check. For a source-built run, append `--run-receipt /path/to/run/execution.json`. In addition to the field checks, that optional checkout-only path rechecks the retained build record, solver identity, input manifest/files, output and log hashes, and writes a version-3 comparison report. The default standalone comparison remains compatible with the portable bundle. A build receipt alone is not a benchmark result.

## Observed local result

The reusable helper configured and compiled the pinned solver with GCC 16.2.1, CMake 4.4.3, the locally built VTK 9.3.1 SDK and the existing OpenMPI runtime. The resulting executable's SHA-256 is `d29cfe4459f316cd16495deee7a72243614503657df3c9a54bd40f2034092a51`. It uses upstream FSILS with host BLAS/LAPACK; the solver sources were checked again after compilation. The SDK build took about 694 seconds with three workers; the solver build about 140 seconds on this host. These are local elapsed observations, not portable performance promises.

The final source-record-bound native run contains exactly matching geometry, connectivity and domain/mesh labels, with all three output fields inside their original limits:

| Field | Maximum absolute error | RMS absolute error | Components outside unchanged limits |
| --- | --- | --- | --- |
| Displacement | `1.72801e-16` | `2.36090e-17` | 0 / 7,623 |
| Pressure | `1.04564e-8` | `1.91917e-9` | 0 / 2,541 |
| Velocity | `3.21749e-12` | `5.27440e-13` | 0 / 7,623 |

The actual `TimeValue` is exactly `0.0005` in unverified source time units. Both coupled equations appear at every step from 1 through 5 in the retained log. The comparator exits 0. This is one five-step upstream regression, with no field-threshold changes or inserted metadata. It is not a complete cardiac cycle, an independent physical experiment or medical validation.

The source-matched build resolves the field/time gates that failed for the older image-based executable. Source version, compiler and library changes were not isolated, so this does not identify a particular upstream code fix as the cause. The older failure and tighter-stopping control remain unchanged. The result record also hashes 34 initial dynamic dependencies resolved under the declared library paths; it does not certify every runtime-loaded plugin or each dependency's source provenance.

`hemo-sim` tests, Clippy, formatting and Rust 1.88 checks pass. Seven comparator tests and the rebuilt portable bundle's four orchestration tests pass; those fabricated/default tests are separate from the native execution. An opt-in record-binding audit rejects changed build metadata, solver identity, logs, retained inputs and output bytes without modifying the original run. The optional all-in-one VTK-build branch uses the same SDK configuration, but the observed end-to-end helper run used the already-built VTK prefix.

## Upstream evidence and image selection

The [full upstream test run](https://github.com/SimVascular/svMultiPhysics/actions/runs/41143718619) at the pinned revision reports the FSI pipe test passing with one, three and four MPI ranks. This is upstream execution evidence, not a local Heart reproduction.

The [image build job](https://github.com/SimVascular/svMultiPhysics/actions/runs/41143718595) at that revision published **`simvascular/solver`**, digest `sha256:d75c28349b641332ba2a1f491d25206d0dd03317c1681788751e23920f608bd4`. The earlier Heart image was in **`simvascular/svmultiphysics`**, digest `sha256:742942593acf33f6b91f3cd6f6c9db6714ee1e0dd4ae7d0d5b558ff7f3bd811f`. The former is the newer published target to investigate. However, its Dockerfile clones `main` inside the build rather than checking out an explicit solver commit. The workflow revision and provenance metadata alone do not prove which solver source was cloned; this is why the local build uses verified source files.

No new Docker image has been downloaded or run as part of this source-build protocol. The previous image's failed comparison remains failed. The source-matched local five-step regression now passes. Refinement/conservation checks, a matched Heart comparison, anatomical simulation, full coupled cycles and application-specific medical validation remain open.
