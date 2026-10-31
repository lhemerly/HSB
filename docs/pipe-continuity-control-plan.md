# Fixed-wall continuity controls

Three accepted Stokes FSI steps failed a later, independently declared
[row-wise continuity check](svmultiphysics-pipe-continuity-plan.md). The
solver's global relative algebraic residual does not directly bound every
continuity row. This controlled experiment tests whether tightening that
linear solve is sufficient on the same converted pipe in a simpler fixed-wall
case. It is not a moving-wall or full FSI validation.

Before running, fix the following protocol. Use the converted fluid mesh,
zero initial and wall velocities, numerical density `1`, viscosity `0.04`,
start/end pressures `50000`/`0`, Stokes mode, and timestep `1e-4`. Both new
controls use sparse relative tolerance `1e-11`, the existing linear work
limit, and the same previously declared row limits `1e-10 + 1e-7 * scale`.
The `step_tight` control records the tight solve without enforcing the new
row gate; `step_continuity` enables the gate. The original archived fixed-wall
step used relative tolerance `1e-9` and remains unchanged.

Run preflight first, then each control in a fresh output path with a 30-minute
wall-clock limit. Preserve errors and partial output. Independently audit
continuity, momentum and boundary flux for every written control. A successful
experiment requires both controls to complete, both to pass those independent
checks, and their velocity and pressure arrays to match exactly. Compare the
archived original field against the same independent continuity gate as a
separate baseline; its outcome does not change historical checks. If either
new solve or audit fails, record that outcome and do not loosen the limits.

```sh
cargo build --release --locked -p hemo-solver-3d --features tetra-stokes --example svmultiphysics_pipe_fluid_probe
target/release/examples/svmultiphysics_pipe_fluid_probe \
  /tmp/heart-sv-pipe-tetra/fluid.vtu /tmp/heart-sv-pipe-tetra/fluid-boundary-tags.json \
  admit_continuity /tmp/heart-pipe-continuity-preflight.json
timeout --signal=INT --kill-after=30s 1800s target/release/examples/svmultiphysics_pipe_fluid_probe \
  /tmp/heart-sv-pipe-tetra/fluid.vtu /tmp/heart-sv-pipe-tetra/fluid-boundary-tags.json \
  step_tight /tmp/heart-pipe-tight.json
timeout --signal=INT --kill-after=30s 1800s target/release/examples/svmultiphysics_pipe_fluid_probe \
  /tmp/heart-sv-pipe-tetra/fluid.vtu /tmp/heart-sv-pipe-tetra/fluid-boundary-tags.json \
  step_continuity /tmp/heart-pipe-gated.json
```

For each written result use `audit_svmultiphysics_pipe_fsi_continuity.py`,
`audit_svmultiphysics_pipe_fsi_momentum.py` and
`audit_svmultiphysics_pipe_fluid_probe.py`, each with the mesh, tags, result
and a fresh report path. If both results exist, use
`compare_pipe_continuity_controls.py` with both result paths and a fresh
report path. The scripts' synthetic tests exercise mode and configuration
guards. Source units, mesh/time refinement, upstream agreement and clinical
accuracy remain unverified regardless of the outcome.

The full-mesh [preflight](evidence/pipe-continuity-control-preflight.json)
passed, and an existing output was rejected without modification. The archived
fixed-wall [baseline continuity audit](evidence/pipe-continuity-baseline-audit.json)
passed all 8,509 rows, with maximum row-to-limit ratio `0.787`. This differs
from the observed moving-wall FSI failures; the cause is not yet established.
The tight control completed after 600 sparse iterations. Its [continuity](evidence/pipe-continuity-tight-audit.json)
and [flux](evidence/pipe-continuity-tight-flux.json) audits passed, as did the
[momentum audit](evidence/pipe-continuity-tight-momentum.json); the
independent maximum weak divergence was `8.18e-12` and the maximum row-to-limit
ratio was `0.00567`. Its [trace](evidence/pipe-continuity-tight-trace.json.gz)
and [receipt](evidence/pipe-continuity-tight-result.json) are retained. The
matching gated control completed and passed its [continuity](evidence/pipe-continuity-gated-audit.json)
and [flux](evidence/pipe-continuity-gated-flux.json) checks, as well as its
[momentum audit](evidence/pipe-continuity-gated-momentum.json). Its velocity and
pressure arrays [match the ungated control exactly](evidence/pipe-continuity-controls-comparison.json).
Its [trace](evidence/pipe-continuity-gated-trace.json.gz) and
[receipt](evidence/pipe-continuity-gated-result.json) are retained. Both
controls therefore satisfy the declared fixed-wall checks. This reduction does
not establish what happens on the moving FSI mesh.
