# Frozen-feature response-head fitting

Direct fitting of the final affine decoder layers lowers the ordinary training
objective by **5.747%**, from 0.029443 to 0.027751. It remains rejected: worst
regional velocity error changes only from **41.654% to 41.246%**. No validation
or reserved evaluation fields are loaded. The geometry encoder and both
decoder nonlinear prefixes remain exactly unchanged.

## Linear problem

The [response model](coronary-response-operator.md) contracts geometry-dependent
kernels with six inlet-history terms and three pressure-history terms per
outlet. Freeze the activations entering the final affine layers and append a
constant bias feature. Both prefixes have 64 hidden features, so the shared
linear design has `(6 + 3) × (64 + 1) = 585` columns per output channel.

For a point `n`, outlet `j`, hidden feature `h`, inlet term `k` and pressure lag
`l`, its row contains:

```text
flow columns[k,h]     = flow_history[k] × flow_features[n,h]
pressure columns[l,h] = sum_j pressure_history[j,l] × pressure_features[n,j,h]
```

The fit changes 2,340 final-layer parameters shared across all three training
geometries. It does not fit a separate coefficient vector to each point. Inputs,
spatial weights, normalization, pressure gauge and inference architecture stay
unchanged. Targets are the float64 normalized reference fields used by the
reported ordinary objective; the original spatial weights remain float32.

Two streaming QR factorizations accumulate weighted design and residuals:
one for the three velocity outputs, one for pressure. Each sees 110,592 rows.
The residual is measured against the original affine coefficients. The solver
scales columns by their weighted norms, floors the scale at `1e-6` of the
largest norm, then computes the minimum scaled-norm coefficient increment
using truncated SVD. It does not solve normal equations or change temporal
loss weights.

Five relative singular cutoffs are fixed before fitting: `1e-2`, `1e-3`,
`1e-4`, `1e-5`, `1e-6`. The unchanged initial model is also a candidate. Each
exported float32 model must match the float64 affine realization on every
training frame using `rtol=3e-5, atol=2e-5`. Selection minimizes the ordinary
training objective among candidates passing the numerical and absolute gates;
if none passes the absolute gates, the numerical-passing minimum is retained
as a rejected diagnostic. Only a frozen training-passing candidate may open
the existing validation fields and baselines.

## Result

| Training case | Initial global velocity | Fitted global velocity | Initial worst regional velocity | Fitted worst regional velocity |
| --- | ---: | ---: | ---: | ---: |
| 0136 | 16.503% | 16.349% | 28.627% | 27.874% |
| 0140 | 15.157% | 15.093% | 40.901% | 40.885% |
| 0139 | 11.785% | 11.410% | 41.654% | 41.246% |

The maximum pressure-difference error is 13.607%. All six candidate records
pass numerical realization checks, but none passes the regional velocity
threshold. These are training-case measurements, not independent accuracy.

The three finest cutoffs produce the **same exported model** and retain rank
576 for both velocity and pressure. Retained condition numbers are about
1,603 and 3,442. The selected cutoff is `1e-4`; model SHA-256 is
`a5003e198e67c77e5a3fa33aca7f9093a5c4b0c7388608caab96c41a6641aa6c`.
The fit command takes 14.26 seconds, and its independent audit 20.32 seconds.

This rank plateau and modest improvement make further final-head optimization
an unpromising next step for the large regional errors. They do not prove the
whole nonlinear architecture has reached its best possible fit. The subsequent
[full-batch feature refinement](coronary-feature-refinement.md) tests nonlinear
optimization while preserving the ordinary field objective.

## Verification and scope

The [check record](evidence/coronary-heads-checks.json) pins **338 sources**, with
all preceding 335 unchanged, and four successful commands. **75 linear checks**
cover affine equations, exact unchanged-layer restoration, streaming/direct
solves, rank control, partition changes and malformed/non-training inputs.
The **18 existing operator checks**, including 132-scalar gradients, also pass.

The [audit](evidence/coronary-heads-audit.json) independently captures the
decoder inputs, reconstructs the design and refactors entire-case blocks in
reversed case/frame order using SciPy QR. Its independent least-squares solver
matches fitted coefficients within `7.61e-9`; relative factor Gram differences
are below `3.09e-15`. Every reported metric, all **18 case trajectories / 324
frames**, exact serialized kernels and exported-model replays pass. Maximum
float32-versus-affine error is `2.42e-6`; separate float64 kernel contraction
differs by at most `1.60e-6` in normalized output.

This is a Python research fitter. Native response integration, full-volume
inference, verified units/timestamps, independent anatomy/physiology validation
and conservative stateful 3D coupling remain unfinished. No new Rust or GPU
execution is claimed.

```sh
OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 data/surrogate-3d-validation/environment/reference/bin/python scripts/fit_coronary_linear_heads.py --output data/new-head-fit
OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 data/surrogate-3d-validation/environment/reference/bin/python scripts/validate_coronary_linear_heads.py --root data/new-head-fit --output data/new-head-audit
```
