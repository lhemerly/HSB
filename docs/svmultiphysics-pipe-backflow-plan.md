# Backflow-enabled converted-pipe experiment

The [P2 backflow implementation](p2-backflow-plan.md) passed bounded
fixed-mesh, translating-mesh, midpoint, FSI and fluid-checkpoint tests.
This experiment adds its coefficient `0.2` to the converted pipe's `start`
traction faces, following the boundary specified in the pinned
[svMultiPhysics input](https://github.com/SimVascular/svMultiPhysics/blob/100b5ac4ea54e501e7750efb669339c63963fc14/tests/cases/fsi/pipe_3d/solver.xml).
All other numerical inputs, nonlinear solve settings, coupling gates and
work limits match the [nonlinear pipe experiment](svmultiphysics-pipe-nonlinear-plan.md).
The complete selection and coefficient are recorded in each trace and in the
sequence manifest. Mesh velocity is recorded at the beginning and end of
each quadratic mesh trajectory.

The full-mesh [preflight receipt](evidence/svmultiphysics-backflow-pipe-preflight.json)
records 320 selected inlet triangles; an independent topology reconstruction
matched their native face indices. Output no-overwrite checks and synthetic
auditor tests passed. Preflight does not perform a coupled solve or prove
runtime convergence.

The bounded backflow-enabled sequence was interrupted after one solver-accepted
step. Independent solid, interface, flux and momentum checks passed, but the
row-wise continuity check failed for 2,624 of 8,509 rows, with maximum
row-to-limit ratio 2.450. See the [audit results](evidence/interrupted-pipe-audits.json)
and [partial-run receipt](evidence/interrupted-pipe-sequences.json).

The per-step auditor checks the recorded coefficient, face metadata,
nonlinear convergence, solid and interface consistency, mesh kinematics and
state links. The independent momentum auditor reconstructs the selected
start-face indices from mesh topology and integrates the ALE-relative
backflow term, in addition to fluid momentum and weak divergence. Its
previously declared normalized momentum and reaction limits remain `1e-7`;
fourth- and fifth-order quadrature must agree to `1e-10` on the same scale.
Because the backflow integrand has a kink where normal relative velocity
changes sign, that quadrature check can fail even when a solver step is
accepted; retain and report such a result rather than relaxing the gate.

After preparing meshes with the [conversion guide](svmultiphysics-pipe-conversion.md),
run with a new output directory and a four-hour limit:

```sh
cargo build --release -p hemo-coupling --features p2-fsi --example svmultiphysics_pipe_fsi_probe --locked
timeout --signal=INT --kill-after=30s 14400s target/release/examples/svmultiphysics_pipe_fsi_probe \
  /tmp/heart-sv-pipe-tetra/fluid.vtu /tmp/heart-sv-pipe-tetra/fluid-boundary-tags.json \
  /tmp/heart-sv-pipe-tetra/solid.vtu /tmp/heart-sv-pipe-tetra/solid-boundary-tags.json \
  multisecant_backflow_80_sequence /tmp/heart-pipe-backflow-sequence \
  2> /tmp/heart-pipe-backflow-sequence.log &&
python3 scripts/audit_svmultiphysics_pipe_fsi_sequence.py \
  /tmp/heart-pipe-backflow-sequence /tmp/heart-pipe-backflow-sequence-audit
```

After the sequence and its state-link audit succeed, check fluid momentum in
each step with new output paths:

```sh
for step in 001 002 003 004 005; do
  OPENBLAS_NUM_THREADS=1 python3 scripts/audit_svmultiphysics_pipe_fsi_momentum.py \
    /tmp/heart-sv-pipe-tetra/fluid.vtu /tmp/heart-sv-pipe-tetra/fluid-boundary-tags.json \
    "/tmp/heart-pipe-backflow-sequence/step-${step}.json" \
    "/tmp/heart-pipe-backflow-momentum-${step}.json" || break
done
```

The completion manifest is written only after all five steps are accepted.
Retain partial traces and the exit status on failure or timeout. This is not
yet a matched upstream solver comparison: units, mesh, discretization, mesh
motion, time integration and potentially boundary semantics still differ.
Passing this experiment would not establish physical or clinical validity.
