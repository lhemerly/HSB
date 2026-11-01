# Reproducing the upstream 3D FSI pipe

November 1 update: the [relocated native image-based run](svmultiphysics-native-pipe.md)
completes the unchanged five-step case but fails field/time gates. A subsequent
[source-matched native build](svmultiphysics-source-build.md) passes the original
geometry, three-field and output-time checks. The Docker-specific protocol below
has not been executed here; the passing source-build result is a separate bounded
regression, not a matched Heart or medical validation.

This protocol runs svMultiPhysics itself on its published pipe regression;
it is a prerequisite for an external comparison, not yet a comparison with
Heart or medical validation. The input and reference are from
[svMultiPhysics commit `100b5ac`](https://github.com/SimVascular/svMultiPhysics/tree/100b5ac4ea54e501e7750efb669339c63963fc14/tests/cases/fsi/pipe_3d).
The executable is the official x86-64 container image pinned by manifest
digest `sha256:742942593acf33f6b91f3cd6f6c9db6714ee1e0dd4ae7d0d5b558ff7f3bd811f`.
The image's source commit has not been established, so its version may differ
from the pinned test and reference. The original `solver.xml`, input meshes,
faces and reference result are downloaded and hash-verified before use.

## Run on a Docker-capable Linux host

A [portable input bundle](svmultiphysics-offline-bundle.md) is also available when the pinned case files have already been prepared; it needs only the pinned image to be pulled. It has not been tested with a real Docker solver in this environment.

Install Docker and Python 3 with NumPy, ensure Docker is running and the
current user can use it, then run from this checkout:

```sh
bash scripts/run_svmultiphysics_upstream_pipe.sh /tmp/heart-svmp-reference-run
```

The output directory must not already exist. The script downloads the
verified public case, pulls the image by digest, records its image metadata,
and runs the image's Trilinos-build binary with one MPI rank and a 45-minute
solver limit. Network access is disabled for the actual solve. It retains
the input, solver log, solver exit code and `1-procs/result_005.vtu`; it then
writes `comparison.json` using the tolerances in the pinned upstream test:
absolute plus relative `1e-10` for displacement, `1e-6` for pressure and
`1e-7` for velocity. An output mismatch returns a nonzero exit and leaves the
report for inspection. Download and image-pull failures can leave a partial
directory; use a fresh directory for a retry.

The comparator requires exactly matching coordinates, cell connectivity,
cell types and domain/mesh labels before comparing corresponding points. It
will reject a different ordering instead of silently aligning coincident
interface points. Its full reproduction check also requires a single finite
scalar `TimeValue` in VTK field data within `1e-10` of `0.0005` in the
case's numerical time units (five steps of `1e-4`). ASCII, inline compressed
binary and appended compressed binary values are supported. Missing time
metadata leaves the field result available but makes the full check return
nonzero; an incorrect time does likewise. The timestamp is output metadata,
not independent proof that the solver executed every intended step, so also
inspect the solver log. A passing comparison is a regression check for one
five-step case, not proof of general numerical accuracy.

## Current evidence and limitations

The [comparator](../scripts/compare_svmultiphysics_upstream_run.py) produced
zero field differences when run against the pinned reference itself. The
reference has no `TimeValue`, so the updated full check correctly leaves that
self-comparison unverified and exits nonzero. Synthetic insertions of a
correct or incorrect timestamp into a copy exercised the pass and mismatch
paths; tests also cover absent, malformed, duplicated, misplaced and encoded
time metadata, changed pressure and geometry, input hash, nonfinite values
and mismatched shapes. The [check record](evidence/svmultiphysics-time-gate.json)
pins this evidence. The earlier self-comparison report used the preceding
comparator. Neither self-comparison nor inserted metadata is an svMultiPhysics
simulation.

We independently verified the image manifest and selected PETSc executable
and library layers, then attempted a local launch. MPI initialization failed
when the execution sandbox rejected its socket calls; [the receipt](evidence/svmultiphysics-local-launch.json)
records that original result. The later [native follow-up](svmultiphysics-native-pipe.md)
fixes runtime relocation and home lookup and executes the case; that image-based
attempt remains failed. A subsequent source-matched build passes the original
field/time gates as described above. The repository's
GitHub Actions page showed its existing workflow disabled; the last displayed
[run](https://github.com/lhemerly/heart/actions/runs/40370102438) failed to
start on 2026-10-26 because GitHub reported an account payment or spending
limit problem. This historical error does not establish the account's current
billing status.

The local backflow experiment is a separate Heart run. Even if this upstream
reproduction passes, the two use different meshes, fluid and mesh-motion
formulations and time integrators, and the source units are not verified.
Those differences must be matched or independently quantified before using a
field difference as a Heart accuracy gate.
