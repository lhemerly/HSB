# Five-step converted-pipe FSI sequence

The [one-step converted-pipe run](svmultiphysics-pipe-fsi-warm-80-plan.md#observed-result)
passed its declared solver and independent solid/interface checks. The upstream
reference is at step five; matching its time requires advancing actual fluid
and solid states through five steps, not changing a timestamp. The
[sequence API](hyperelastic-fsi-sequence.md) has passed bounded synthetic
continuity tests.

Add a separate probe mode that writes one immutable trace for each accepted
step and a completion manifest only after all five finish. Preserve the
one-step physics, tolerances, per-step and aggregate work admissions, and
80-iteration maximum; use constant numerical loads. Include the true prior
solid displacement, velocity, acceleration and force, plus old and endpoint
fluid velocity, pressure, momentum residual and mesh coordinates, in each step
trace, and
record tentative coupling and solid trials. On any failure retain the partial
traces and report that the sequence is incomplete.

Extend the independent auditor for a later trace only when its previous trace
is supplied: check step number and time, matching reference mesh and material,
and exact prior solid- and fluid-state continuity, then reassemble Newmark kinematics,
solid equilibrium and interface force transfer. Preserve the existing
single-step auditor behavior and verify the accepted first-step artifact again.
Synthetic sequence/mutation tests must check rejection of missing or altered
prior state and wrong time. A completed five-step Heart trace and audits
would still not establish source units, matching fluid/mesh equations or
boundary laws, refinement, cross-solver agreement or clinical validity.

After preparing meshes with the [conversion guide](svmultiphysics-pipe-conversion.md),
run with a new sequence output directory. This potentially long experiment is
bounded to four hours:

```sh
cargo build --release -p hemo-coupling --features p2-fsi --example svmultiphysics_pipe_fsi_probe --locked
timeout --signal=INT --kill-after=30s 14400s target/release/examples/svmultiphysics_pipe_fsi_probe \
  /tmp/heart-sv-pipe-tetra/fluid.vtu /tmp/heart-sv-pipe-tetra/fluid-boundary-tags.json \
  /tmp/heart-sv-pipe-tetra/solid.vtu /tmp/heart-sv-pipe-tetra/solid-boundary-tags.json \
  multisecant_warm_80_sequence /tmp/heart-pipe-fsi-sequence \
  2> /tmp/heart-pipe-fsi-sequence.log &&
python3 scripts/audit_svmultiphysics_pipe_fsi_sequence.py \
  /tmp/heart-pipe-fsi-sequence /tmp/heart-pipe-fsi-sequence-audit
```

Run the audit only after the probe exits successfully. The sequence output
directory may contain partial or incomplete files on failure and has no
completion manifest unless all five steps finish. The audit output directory
must also be new; it has no summary unless every step and state link passes.

## Observed first step

The running Stokes sequence accepted its first step at coupling iteration 51.
Independent [solid and interface](evidence/svmultiphysics-pipe-sequence-step-001-solid-audit.json),
[boundary flux](evidence/svmultiphysics-pipe-sequence-step-001-flux-audit.json),
and [fluid momentum](evidence/svmultiphysics-pipe-sequence-step-001-momentum-audit.json)
checks passed. The complete [compressed first-step trace](evidence/svmultiphysics-pipe-sequence-step-001-trace.json.gz)
and [receipt](evidence/svmultiphysics-pipe-sequence-step-001-result.json) are
available for review. The sequence has not yet completed; no later step or
cross-solver agreement is implied by this result. The independent momentum
check reconstructs the first step's quadratic mesh velocity from its zero
initial state. These frozen probe binaries did not record mesh velocities for
later steps.

For each fully written step, an additional independent flux audit is available:

```sh
python3 scripts/audit_svmultiphysics_pipe_fsi_flux.py \
  /tmp/heart-sv-pipe-tetra/fluid.vtu /tmp/heart-sv-pipe-tetra/fluid-boundary-tags.json \
  /tmp/heart-pipe-fsi-sequence/step-001.json /tmp/heart-pipe-fsi-step-001-flux.json
```

It rebuilds the P2 edge numbering from the input tetrahedra and integrates
velocity over all tagged boundary triangles on the recorded endpoint mesh.
It checks the same absolute and relative net-flux limits as this probe, as
well as boundary completeness, orientation and endpoint cell orientation.
Its synthetic constant-flow, divergent-flow and mutation tests run with
`python3 scripts/test_svmultiphysics_pipe_fsi_flux.py`. The auditor was also
cross-checked against the archived fixed-wall fluid field, repackaged solely
as test input; that check is not an FSI result. This flux check does not
reassemble fluid momentum or establish physical or cross-solver accuracy.
