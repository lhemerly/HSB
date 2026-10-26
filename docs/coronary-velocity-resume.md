# Exact optimizer resume and fixed-budget velocity fit

The fixed 5,000-call resume reduces worst regional training velocity error
from **24.190% to 20.107%**. One region, 0139/lca0, still exceeds the unchanged
20% limit. Pressure fields remain exactly unchanged. The endpoint is rejected;
validation and reserved evaluation remain closed for this run.

The reusable resume command restores the complete prior L-BFGS state without
resetting its history. Independent replay across the run boundary reproduces
both the model and full optimizer state exactly in the recorded CPU environment.

The subsequent [fixed-budget fit and validation](coronary-velocity-gate.md)
passes the training gates at its final endpoint, then fails the existing
validation geometry. Its independent audits confirm that transfer failure;
reserved evaluation remains unopened.

## Protocol and interface

`scripts/resume_coronary_velocity.py` accepts `--initial`, `--output`, `--steps`
and `--report-every`. The output directory must be new. A parent may be an
original continuation or a completed resumed run. Admission binds its source
snapshots, training contract, normalization, selected model, prediction and
optimizer files. Parents that opened validation or evaluation, changed the
objective/settings, or failed provenance checks are rejected.

This run starts from the preceding [continuation](coronary-velocity-continuation.md)
model `fa8e5c9d155594a5d41c065186b73a80772dee6b5616dfc609078ac93cd0f0bb`
and its step-5,000 optimizer checkpoint. It performs exactly 5,000 additional
outer calls, ending at cumulative optimizer iteration 10,000. There are 10,471
new closure evaluations and 20,896 cumulative evaluations. Local report steps
run from zero to 5,000; optimizer counters retain their cumulative values.

Architecture, geometry contexts, frozen reference/pressure response, training
cases, normalization, constraint objective and complete acceptance gates are
unchanged. Reports occur every 500 calls; only the fixed final endpoint is
selected. Every report saves and reloads a complete model-bound optimizer state.
No validation data influences this fit or its selection.

The final model SHA-256 is
`0b15c340974c77830695a2ec44717440effb9719ada7e1488614bad5d697af02`.

## Results

| Training measurement | Parent endpoint | After 5,000 resumed calls |
| --- | ---: | ---: |
| Constraint objective | 0.0327857 | 0.000617110 |
| Ordinary four-field objective | 0.0271957 | 0.0250294 |
| 0136 global velocity relative L2 | 19.568% | 19.502% |
| 0140 global velocity relative L2 | 19.536% | 19.502% |
| 0139 global velocity relative L2 | 19.498% | 17.358% |
| Worst regional velocity relative L2 | 24.190% | 20.107% |
| Maximum pressure-difference relative L2 | 4.391% | 4.391% |
| Failing velocity regions | 4 | 1 |
| All training accuracy gates pass | No | No |

The final 0140/lad1 error is 19.833%; 0139/rca1 and rca2 are 19.548% and
19.535%. The remaining failure is 0139/lca0 at 20.107405%. Its proximity to
20% does not satisfy the strict gate. All final numerical realization checks
pass, with maximum normalized float64 contraction discrepancy `1.11e-6`.
Pressure predictions remain bit-for-bit equal to the parent endpoint.

These are training results on three sampled public geometries, not independent
patient or full-volume accuracy. Case-file physical units and timing provenance,
native integration, intervention generalization and scientific acceptance remain
unresolved. This checkpoint makes no convergence or representational-bound claim.

## Verification and reproduction

The [check record](evidence/coronary-velocity-resume-checks.json) pins **358
sources**, with all preceding 356 unchanged. Six commands pass: syntax,
analytic checks, nested resume, nested audit, full fitting and independent audit.
Checks include 42 velocity-module properties, 24 finite-difference parameter
scalars, 14 checkpoint checks and 10 resume-protocol guards. A three-step smoke
run and a two-step resume from that smoke endpoint verify both parent types.

The [independent audit](evidence/coronary-velocity-resume-audit.json) reconstructs
geometry/kernels, recomputes every reported metric and gate, and exactly replays
**33 case trajectories / 594 frames**. All ten optimizer checkpoints pass their
binding, tensor and counter checks. The auditor restores the actual parent
optimizer at cumulative iteration 5,000 and executes 500 calls, reproducing the
archived local step-500 model and complete optimizer state exactly. The maximum
contraction discrepancy across all reports is `1.51e-6`; 81,819 trainable
parameter scalars change, with the reference and unused pressure rows unchanged.

The full fit records 610.69 seconds internally; the audit takes 81.11 seconds.
Exact replay is verified with the pinned Python 3.11.14, PyTorch 2.6.0 CPU,
NumPy 1.26.4 and four-thread environment. Portability across hardware or library
versions is not asserted. No new Rust, GPU or full-workspace test run is claimed.

After restoring the private release assets, reproduce into a new directory:

```bash
OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 \
  data/surrogate-3d-validation/environment/reference/bin/python \
  scripts/resume_coronary_velocity.py \
  --initial data/coronary-velocity-continuation-validation/fit \
  --output data/reproduced-velocity-resume --steps 5000 --report-every 500
OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 \
  data/surrogate-3d-validation/environment/reference/bin/python \
  scripts/validate_coronary_velocity_resume.py \
  --root data/reproduced-velocity-resume --output data/reproduced-velocity-resume-audit
```

All preflights, models, predictions, optimizer states, source snapshots, contexts,
logs and audits are retained under `data/coronary-velocity-resume-validation/`
and in the private [resume release](https://github.com/lhemerly/heart/releases/tag/coronary-velocity-resume-2026-10-26).
The full cardiovascular specification remains incomplete.
