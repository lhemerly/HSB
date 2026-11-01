# Portable upstream pipe regression

A later [native Rust runner](svmultiphysics-native-pipe.md) uses this verified case
without Docker. Its image-based run fails the reference gates, while the subsequent
[source-matched build](svmultiphysics-source-build.md) passes the unchanged field
and output-time checks. The Docker execution path below remains unverified.

The portable bundle contains the pinned public svMultiPhysics pipe case, stored reference, license and comparison scripts. It verifies every case file against the pinned manifest before a run and again after copying it to the output directory. The bundle contains no solver image or patient data. The official upstream project documents container execution with the Trilinos-built solver; see its [Docker instructions](https://github.com/SimVascular/svMultiPhysics/blob/main/README.md#docker). The image in this bundle is pinned by digest, but the exact source revision used to build it has not been established.

On a non-root Linux x86-64 host with Docker access, Python 3 and NumPy, extract the bundle and run:

```sh
tar xzf heart-svmultiphysics-pipe-bundle-v3.tar.gz
cd heart-svmultiphysics-pipe-bundle-v3
bash scripts/run_svmultiphysics_pipe_offline.sh /absolute/path/to/new-output
```

The output path must not exist and cannot contain a comma or newline. The runner pulls `simvascular/svmultiphysics` at the recorded digest; it disables networking in the solver container and sets a 45-minute solver limit. It retains the copied inputs, image inspection, solver log, exit code and comparison report. If the solver fails or writes no result, inspect `solver.log`; if output time metadata is missing or wrong, the comparison fails even when its fields agree. Output from a failed run is retained. The upstream reference has no time metadata, so its time is inferred from the case input and filename.

To rebuild the bundle from an existing verified case in a source checkout:

```sh
python3 scripts/build_svmultiphysics_pipe_bundle.py /path/to/existing/pipe-case /path/to/new-bundle
python3 scripts/test_svmultiphysics_pipe_bundle.py /path/to/new-bundle
```

The bundled input receipt, solver input, meshes and reference are pinned to the same revision as the existing [upstream reproduction protocol](svmultiphysics-upstream-reproduction.md). The [preparation record](svmultiphysics-offline-bundle-plan.md) explains the checks. The fake-Docker tests validate orchestration and failure reporting; they do not execute the solver. A real Docker/MPI run is still needed, and even a passing upstream regression does not establish matched Heart results, general numerical accuracy, or clinical suitability.
