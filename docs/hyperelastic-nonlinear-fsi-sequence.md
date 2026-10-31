# Nonlinear finite-strain FSI sequence

`trial_hyperelastic_nonlinear_sequence_full_inspected` advances one to five
backward-Euler steps on the standalone matching interface with a nonlinear,
Newton or line-search Newton fluid mode and constant supplied loads. Each
accepted endpoint fluid model is bound before the next step. The callback
receives the actual preceding solid and fluid states and rebound endpoint
fluid state; callbacks observe tentative or accepted work as documented and
their side effects are not rolled back on later failure.

Each fluid coupling solve starts without a coupling-iterate warm start. The
opt-in extended entry point admits at most 100 coupling iterations, subject
to per-solve limits, checked aggregate work reservation and the existing
physical acceptance checks. The older entry points retain their limits and
the existing Stokes sequence retains its warm start.

The focused fixture uses a pressure difference to drive flow. Its assertions
check nonlinear solve activity, fluid and solid state continuity, time,
differences from a Stokes step, mode and iteration limits, cancellation and
work limits. A separate auditor can reconstruct the solid equilibrium,
interface force transfer and Newmark kinematics and check recorded state
links; it does not independently reassemble the fluid momentum equation.

The recorded fixture completed five nonlinear steps. Its independent
[audit](evidence/hyperelastic-nonlinear-sequence-audit.json) passed and nine
state or force mutations were rejected. The complete
[compressed trace](evidence/hyperelastic-nonlinear-sequence-trace.json.gz)
and [receipt](evidence/hyperelastic-nonlinear-sequence-result.json) retain the
results and digests. The same regression also exercises one bounded step each
with Newton and line-search Newton. It is not a nonlinear pipe result.

```sh
gzip -dc docs/evidence/hyperelastic-nonlinear-sequence-trace.json.gz > /tmp/heart-nonlinear-trace.json
python3 scripts/audit_hyperelastic_matching_fsi.py /tmp/heart-nonlinear-trace.json /tmp/heart-nonlinear-audit.json
python3 scripts/test_hyperelastic_nonlinear_sequence_audit.py /tmp/heart-nonlinear-trace.json
```

The full coupling regression passed all four tests and formatting passed.
Targeted Clippy passed with three existing dependency lint categories allowed;
strict Clippy on the installed toolchain reported warnings in unchanged
mechanics and fluid code. The receipt records that limitation.

This remains a bounded research implementation. It does not establish
equivalence to svMultiPhysics: that case has different mesh and time
integration formulations and a specified backflow term. The path is not yet
integrated with circulation, mortar or checkpoints; source units, refinement,
cross-solver agreement and clinical validation remain open.
