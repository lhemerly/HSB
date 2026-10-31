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
available for review. The independent momentum
check reconstructs the first step's quadratic mesh velocity from its zero
initial state. These frozen probe binaries did not record mesh velocities for
later steps. A subsequently declared independent [weak continuity gate](svmultiphysics-pipe-continuity-plan.md#observed-results)
failed for this first step; the earlier momentum and flux checks did not gate
individual continuity rows.

## Observed second step

The solver accepted the second step at iteration 44 with displacement residual
`1.3133308919555109e-9`, below its relative-tolerance-based limit of about
`2.015419179e-9`. The independent coupled auditor rejected the trace because
the predeclared absolute limit is `1e-9`; this limit was not changed after the
run. The independent [boundary flux check](evidence/svmultiphysics-pipe-sequence-step-002-flux-audit.json)
passed. The [trace](evidence/svmultiphysics-pipe-sequence-step-002-trace.json.gz)
and [result receipt](evidence/svmultiphysics-pipe-sequence-step-002-result.json)
preserve the outcome. A successful solver step or flux check does not make the
coupled audit pass; the full sequence remains independently unverified. The
subsequent [weak continuity gate](svmultiphysics-pipe-continuity-plan.md#observed-results)
also failed for this step.

## Observed third step

The solver accepted step three at iteration 42 with displacement residual
`4.386859173813903e-9`, below its relative-based limit of about `4.4582e-9`
but above the independent coupled audit's unchanged `1e-9` limit. The
independent coupled audit rejected it. Its [boundary flux audit](evidence/svmultiphysics-pipe-sequence-step-003-flux-audit.json)
passed, while the separately declared [weak continuity audit](evidence/svmultiphysics-pipe-sequence-step-003-continuity-audit.json)
failed. The [momentum audit](evidence/svmultiphysics-pipe-sequence-step-003-reconstructed-momentum-audit.json)
passed using mesh velocity reconstructed under the frozen probe assumptions;
that velocity was not recorded during the original run. The [compressed trace](evidence/svmultiphysics-pipe-sequence-step-003-trace.json.gz)
and [receipt](evidence/svmultiphysics-pipe-sequence-step-003-result.json)
preserve the result. The complete sequence is not independently accepted.

## Observed fourth step

The solver accepted step four at iteration 42 with displacement residual
`3.4643e-9`, below its relative-based limit `7.6782e-9` but above the
independent coupled audit's unchanged `1e-9` limit. The independent coupled
audit rejected it. The [boundary flux audit](evidence/svmultiphysics-pipe-sequence-step-004-flux-audit.json)
passed and the [weak continuity audit](evidence/svmultiphysics-pipe-sequence-step-004-continuity-audit.json)
failed. The [momentum audit](evidence/svmultiphysics-pipe-sequence-step-004-reconstructed-momentum-audit.json)
passed using mesh velocity reconstructed under the frozen probe assumptions;
that velocity was not recorded during the original run. The [compressed trace](evidence/svmultiphysics-pipe-sequence-step-004-trace.json.gz)
and [receipt](evidence/svmultiphysics-pipe-sequence-step-004-result.json)
preserve the result. The complete sequence remains independently unverified.

## Observed fifth step and completion

The solver completed all five steps ([manifest](evidence/svmultiphysics-pipe-sequence-completed-manifest.json)).
The independent sequence audit stopped at step two's predeclared displacement
gate failure; it did not produce a passing full-sequence report. The separately
audited fifth step was accepted by the solver at iteration 40 with displacement
residual `2.6564e-9`, above the independent `1e-9` limit. Its
[continuity audit](evidence/svmultiphysics-pipe-sequence-step-005-continuity-audit.json)
failed in 2,034 of 8,509 rows. Its [flux](evidence/svmultiphysics-pipe-sequence-step-005-flux-audit.json)
and [momentum](evidence/svmultiphysics-pipe-sequence-step-005-reconstructed-momentum-audit.json)
checks passed; the latter uses reconstructed, not recorded, mesh velocity.
The [step receipt](evidence/svmultiphysics-pipe-sequence-step-005-result.json),
[trace](evidence/svmultiphysics-pipe-sequence-step-005-trace.json.gz), and
[completion receipt](evidence/svmultiphysics-pipe-sequence-completed-result.json)
preserve the evidence. Solver completion is not independent acceptance.

The old probe did not record its mesh velocities. An independent reconstruction
solves the old-mesh harmonic extension from the recorded structural velocity
under this probe's boundary assumptions. Its small affine and dense reference
tests pass. For the second step, the full-mesh reconstruction agrees within
`4.45e-15` with a separate run of Heart's harmonic solver given the same mapped
boundary displacement ([comparison receipt](evidence/svmultiphysics-pipe-sequence-step-002-harmonic-comparison.json)).
That comparison does not independently establish the interface mapping or
compare against a velocity recorded during the original solve.

With this reconstructed mesh velocity, the [independent momentum audit](evidence/svmultiphysics-pipe-sequence-step-002-reconstructed-momentum-audit.json)
passed with normalized free residual `2.48e-10`. It is conditional on the
reconstruction assumptions and does not change the failed coupled convergence
check. The reconstruction and momentum check can be rerun from the archived
trace and converted input mesh:

```sh
cargo build --release --locked -p hemo-solver-3d --features tetra-stokes --example tetra_harmonic_reconstruction_probe
python3 scripts/compare_svmultiphysics_pipe_harmonic.py \
  /tmp/heart-sv-pipe-tetra/fluid.vtu /tmp/heart-sv-pipe-tetra/fluid-boundary-tags.json \
  /tmp/heart-pipe-fsi-sequence/step-002.json \
  target/release/examples/tetra_harmonic_reconstruction_probe /tmp/heart-harmonic-comparison
python3 scripts/audit_svmultiphysics_pipe_fsi_reconstructed_momentum.py \
  /tmp/heart-sv-pipe-tetra/fluid.vtu /tmp/heart-sv-pipe-tetra/fluid-boundary-tags.json \
  /tmp/heart-pipe-fsi-sequence/step-002.json /tmp/heart-step-002-momentum.json
```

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
