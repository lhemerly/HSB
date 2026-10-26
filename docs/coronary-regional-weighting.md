# Matched regional-weight continuations

Both fixed-duration continuations of the [response prototype](coronary-response-operator.md)
remain rejected. Reducing the regional RMS floor from 10% to 1% improves some
small regions, but increases the worst regional velocity error from **41.654%
to 44.259%**. The existing default floor and acceptance gates remain unchanged.
No validation or reserved evaluation fields were loaded by this experiment.

## Controlled experiment

The isolated `coronary_regional_weights.py` module retains the original guards
and reproduces the 10% weights exactly. The alternative floor changes only
training weights; conditioning, targets, inference and absolute error metrics
are unchanged. Both arms begin from response model
`219d9598ce35c6e55738bab985b889f1e9ccebde11601cc7bf74398acdc853ee`.

Each arm receives 2,000 additional full-trajectory updates with fresh Adam,
the same shuffled training-case schedule, seed 20261026, learning rate 0.0003
decaying to 0.00003, and gradient clipping at 1. Reports occur every 100 updates.
Selection uses the fixed endpoints, rather than the best intermediate report.
Only an endpoint passing every training global and regional velocity (<20%)
and pressure-difference (<30%) threshold could proceed to existing validation.
Neither qualifies, so no arm is selected.

| Training case | Control global velocity | Lower-floor global velocity | Control worst regional velocity | Lower-floor worst regional velocity |
| --- | ---: | ---: | ---: | ---: |
| 0136 | 16.503% | 16.533% | 28.627% | 28.835% |
| 0140 | 15.157% | 15.323% | 40.901% | 38.681% |
| 0139 | 11.785% | 12.510% | 41.654% | 44.259% |

The maximum pressure-difference error across global and regional measurements
is 15.892% for control and 15.626% for the lower floor. These are errors on
training cases, not independent accuracy evidence. Comparing the arms' raw
training loss values is inappropriate because their weights differ.

Control endpoint SHA-256:
`f90428c70b349a997fc73711d01985d480d90bd22a7cebb76f46822bee835dbd`.
Lower-floor endpoint SHA-256:
`64b52cf8b485cfa4c3230c4ff11b5599d47d7e4ea5c0c2b03762e99f1a1a3eb2`.
The paired training command took 807.75 seconds; the independent audit command
took 6.64 seconds on the existing CPU reference environment.

## Verification and limits

The [check record](evidence/coronary-weighting-checks.json) pins 332 sources;
all preceding 329 sources are unchanged. Four commands pass: syntax, analytic
checks, paired training and independent audit. The
[audit](evidence/coronary-weighting-audit.json) covers 24 weight/gate checks,
18 response-operator checks including a 132-scalar gradient check, independent
weight reductions, all 126 reported case trajectories, source/initial-model
bindings, identical initial predictions, endpoint replay and exact serialized
kernel reconstruction. Independent float64 contraction differs by at most
`1.45e-6` in normalized output. Rust, GPU and full-workspace tests were not
rerun for this Python-only experiment; earlier evidence retains its own scope.

An ancillary training-only basis diagnostic fits separate coefficients at
each spatial sample directly from the field labels. The current boundary
basis has full row rank on the 18 known frames. An unregularized fit therefore
interpolates them; ridge fits have 2.05–3.57% global velocity error and up to
19.60% regional error. RMS-scaled design condition numbers are approximately
6,980–37,186. The [independent audit](evidence/coronary-weighting-basis-audit.json)
binds the design exactly to current response conditioning, checks actual case
targets/weights/reference pressure, and reproduces the ridge solve with
augmented least squares. This demonstrates known-frame representability only:
there is no learned geometry-to-coefficient mapping or withheld-time accuracy
claim. Correlated inputs suggest a future conditioning experiment, but do not
establish the cause of neural fitting errors.

Public case-file units and timestamps remain unresolved. The regional masks
are publisher selections, and the sampled cohort is not independent clinical
validation. Native response integration, full-volume inference, intervention
generalization and closed 3D circulation feedback remain unfinished.

## Reproduction and backup

After restoring the earlier private releases, use the existing pinned reference
environment and new output directories:

```sh
data/surrogate-3d-validation/environment/reference/bin/python scripts/finetune_coronary_regions.py --output data/new-regional-fit --steps 2000 --report-every 100
data/surrogate-3d-validation/environment/reference/bin/python scripts/validate_coronary_finetune.py --root data/new-regional-fit --output data/new-regional-audit
```

The [private checkpoint release](https://github.com/lhemerly/heart/releases/tag/coronary-weighting-2026-10-26)
preserves both models, every reported prediction, weights, contracts, schedules,
source snapshots, smoke runs, logs and the ancillary diagnostic with its exact
script and independent auditor. Existing source/runtime bindings are required;
this experiment does not silently rebuild or replace the admitted native reference.
