# Bounded temporal objective experiment

The fixed 2,000-update endpoint is **rejected**. Worst regional velocity error
is **57.187%**, compared with **41.654%** for the matched frozen control. The
transformed training loss improves while ordinary field accuracy degrades.
The default objective is unchanged; validation and reserved evaluation fields
were not opened by this experiment.

This isolated training module tests whether the response model's correlated
boundary histories make weak temporal directions difficult to fit. It changes
the training norm while preserving the spatial weights, model, input contract
and untransformed acceptance metrics. It is not an inference-time correction.

## Construction

For each training case, assemble the current float32 flow/pressure conditioning
matrix `X`, promoted to float64. Its columns are six inlet-history terms and
three gauge-invariant pressure-history terms per outlet. Remove zero columns
and scale each remaining column to unit RMS. A maximum-first normalization
avoids overflow and underflow. No target fields enter this fit.

Let `G = X Xᵀ / number_of_active_columns`, with eigenvalues `λᵢ` and eigenvectors
`U`. For this experiment set the precision condition limit to 100:

```text
dᵢ = λmax / max(λᵢ, λmax / 100)
pᵢ = dᵢ / mean(d)
A = U diag(sqrt(p)) Uᵀ
loss = sum((A E)² × original_spatial_weights) / (4 × frames)
```

`E` is the normalized predicted-minus-reference field. The resulting temporal
precision is positive definite, has mean eigenvalue one and a condition ratio
at most 100. All-zero inputs and a requested limit of one produce identity.
The implementation bounds frame counts, outlet counts and the condition limit,
rejects non-finite/malformed inputs, and rejects validation/evaluation roles.
The transform is stored separately from the unchanged exported response model.

## Frozen comparison

The experiment starts from the original shared response selection
`219d9598ce35c6e55738bab985b889f1e9ccebde11601cc7bf74398acdc853ee`.
The comparison uses the existing [regional-weight experiment's control](coronary-regional-weighting.md),
not a newly independent run. Both use the original 10% regional floor, fresh
Adam, seed 20261026, the same case order, 2,000 full-trajectory updates, learning
rate 0.0003 decaying to 0.00003 and gradient clipping at 1. Only the temporal
training metric changes. Both endpoints are fixed in advance; intermediate
reports cannot replace them.

The candidate must pass every global and regional training velocity (<20%)
and pressure-difference (<30%) gate before opening existing validation fields.
Existing validation baseline/absolute gates and reserved evaluation isolation
remain unchanged. Training comparisons cannot establish scientific acceptance.

## Fixed endpoint

| Training case | Control global velocity | Temporal global velocity | Control worst regional velocity | Temporal worst regional velocity |
| --- | ---: | ---: | ---: | ---: |
| 0136 | 16.503% | 23.649% | 28.627% | 34.026% |
| 0140 | 15.157% | 23.845% | 40.901% | 49.855% |
| 0139 | 11.785% | 15.828% | 41.654% | 57.187% |

The largest pressure-difference error is 13.999%, versus control's 15.892%.
Temporal loss falls from 0.027237 to 0.013469, but ordinary weighted loss rises
from 0.038728 to 0.050705; the control endpoint reaches 0.029443. The positive
definite metric does not introduce a zero-error nullspace, but changing the
norm changes the tradeoff available to a finite-capacity, finite-duration fit.
This result rejects this particular temporal-loss setting as an improvement;
it does not establish that every form of numerical preconditioning will fail.

Endpoint SHA-256:
`df28cd6727fb365a4c417c3cdbab315a0ff76e6266bc016fecc3b0a69b21305d`.
The training command takes 405.13 seconds and the audit 4.97 seconds. The
next experiment should preserve the ordinary field objective and distinguish
optimization limits from spatial representation limits. A bounded solve of
the final linear decoder heads against frozen learned features is a concrete
candidate; it is not implemented or claimed successful in this checkpoint.

## Verification

The analytic audit checks the symmetric transform against an independent full
SVD precision matrix, bounded positive spectrum, trace normalization, explicit
quadratic loss and analytic gradients. It covers frame permutation, signed
column scaling, outlet permutation, extreme finite scales, zero histories,
identity behavior and malformed/non-training inputs: **42 temporal checks**,
plus **18 existing response-operator checks**, including the 132-scalar gradient
check. The identity-transform smoke run reproduces the previous control model
and all 12 reported case trajectories exactly.

The final record pins **335 sources**, with all preceding 332 unchanged,
and four successful commands. The full audit checks **63 reported case
trajectories**, all 54 endpoint frames and exact serialized kernels, with
independent float64 contraction errors below `1.17e-6`. It independently
reconstructs temporal precision and spatial
weights, recomputes all reported metrics and losses, verifies initial/control
artifact bindings and schedules, and checks serialized endpoint kernels and
field replay. The evidence is in the [check record](evidence/coronary-temporal-checks.json)
and [audit](evidence/coronary-temporal-audit.json). Earlier Rust/GPU evidence keeps
its own scope; no new native or full-workspace run is claimed here.

Public case-file units/timestamps, independent anatomy/physiology validation,
full-volume inference, native response integration and conservative stateful 3D
circulation feedback remain unfinished.

## Reproduction

Restore the preceding private releases and use fresh output directories:

```sh
data/surrogate-3d-validation/environment/reference/bin/python scripts/train_coronary_temporal.py --output data/new-temporal-fit --steps 2000 --report-every 100 --condition-limit 100
data/surrogate-3d-validation/environment/reference/bin/python scripts/validate_coronary_temporal.py --root data/new-temporal-fit --output data/new-temporal-audit
```

The [private artifact release](https://github.com/lhemerly/heart/releases/tag/coronary-temporal-2026-10-26)
preserves transforms, coefficient records, every reported prediction, contracts,
source snapshots, identity/non-identity smoke runs and complete command logs.
