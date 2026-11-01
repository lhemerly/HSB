# Pinned native solver build

The [first native pipe run](svmultiphysics-native-pipe.md) used an official-image executable with an unverified source revision and failed its reference field and output-time gates. This workflow builds the exact upstream input revision, retaining the old result as a failed experiment. Source identity and build completion do not by themselves establish simulation accuracy or clinical validity.

The local VTK SDK has compiled and installed successfully, and its selected
sources still match every pinned blob. The solver's configuration probe also
passed with that SDK, OpenMPI and host BLAS/LAPACK. At this checkpoint the reusable
helper is compiling the source-matched solver; no new benchmark result is claimed.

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

After a successful build, use the existing [Rust native pipe runner](svmultiphysics-native-pipe.md), supplying the new executable, its VTK library directory and the matching MPI library directory. Keep each run and comparison in a new destination. Run the existing independent comparator with the **unchanged** stored-reference field tolerances and required output-time check. Preserve both its exit code and report, including failures. A build receipt is not a benchmark result.

## Upstream evidence and image selection

The [full upstream test run](https://github.com/SimVascular/svMultiPhysics/actions/runs/41143718619) at the pinned revision reports the FSI pipe test passing with one, three and four MPI ranks. This is upstream execution evidence, not a local Heart reproduction.

The [image build job](https://github.com/SimVascular/svMultiPhysics/actions/runs/41143718595) at that revision published **`simvascular/solver`**, digest `sha256:d75c28349b641332ba2a1f491d25206d0dd03317c1681788751e23920f608bd4`. The earlier Heart image was in **`simvascular/svmultiphysics`**, digest `sha256:742942593acf33f6b91f3cd6f6c9db6714ee1e0dd4ae7d0d5b558ff7f3bd811f`. The former is the newer published target to investigate. However, its Dockerfile clones `main` inside the build rather than checking out an explicit solver commit. The workflow revision and provenance metadata alone do not prove which solver source was cloned; this is why the local build uses verified source files.

No new Docker image has been downloaded or run as part of this source-build protocol. The previous image's failed comparison remains failed. The source-matched local benchmark, refinement/conservation checks, anatomical simulation and application-specific medical validation must each be evidenced separately.
