# Full-batch nonlinear response refinement

The fixed endpoint remains **rejected**. Worst regional training velocity error
is **40.740%**, versus 41.246% after the head solve and 41.654% in its original
control. Global errors are 11.242–16.203%. The ordinary training objective
improves, but the regional velocity threshold remains unmet. No validation or
reserved evaluation fields are loaded, and no accepted model is exposed.

This experiment follows the [frozen-feature head solve](coronary-linear-heads.md).
That solve only modestly improves training accuracy, so this run also updates
the geometry encoder and nonlinear decoder prefixes. It preserves the response
architecture, boundary-history inputs, ordinary spatially weighted objective
and global/regional acceptance gates.

## Fixed experiment

The initial model is the head-fitted selection with SHA-256
`a5003e198e67c77e5a3fa33aca7f9093a5c4b0c7388608caab96c41a6641aa6c`.
Before any update, all training predictions and metrics must reproduce that
frozen model exactly. Only the three admitted training cases are loaded.

The optimizer is the existing PyTorch 2.6.0 CPU `LBFGS`, using a full batch of
all three complete 18-frame trajectories. Each closure accumulates one third
of each case's ordinary field-loss gradient. It uses the existing float32
network, targets and spatial weights; reported metrics retain float64 field
arithmetic. No temporal preconditioner is applied.

The fixed settings are learning rate 1, history size 20, strong-Wolfe line
search, `max_iter=1` per outer call, `max_eval=8`, gradient tolerance `1e-9`
and change tolerance `1e-12`. The experiment makes **300 optimizer calls** and
reports every 25. Closure evaluations and actual optimizer iterations are
recorded separately; a line search can evaluate the model more than once.
The underlying optimizer's line-search behavior determines those counts.

Selection uses the final endpoint, not the best intermediate report. The
existing absolute gates must pass for every global and regional training
measurement before one frozen candidate may open the existing validation
fields and baselines. Reserved evaluation remains separate.

## Endpoint result

| Training case | Initial global velocity | Final global velocity | Initial worst regional velocity | Final worst regional velocity |
| --- | ---: | ---: | ---: | ---: |
| 0136 | 16.349% | 16.203% | 27.874% | 27.546% |
| 0140 | 15.093% | 15.046% | 40.885% | 40.740% |
| 0139 | 11.410% | 11.242% | 41.246% | 39.994% |

The maximum pressure-difference error is 13.217%. The ordinary objective falls
from 0.027751 to 0.026899. There are **300 optimizer iterations and 622 closure
evaluations**. The audit confirms **201,024 changed parameter scalars**, including
177,653 in the geometry encoder. The training command takes 371.51 seconds and
the independent audit 4.46 seconds.

Model SHA-256:
`9279c4749c67273feb868ef9e8d16f9f738a5379442aa959506b9db20e140d24`.
The modest improvements from both direct head fitting and this nonlinear run
leave spatial representation and nonlinear optimization as unresolved limits.
This does not prove an architectural impossibility. Further work should test
stronger local/multiscale geometric representation rather than treating more
iterations or a changed loss norm as established solutions.

## Verification and interpretation

The two-call smoke run passes independent field/metric and exported-model
audits. The final [check record](evidence/coronary-feature-checks.json) pins
**340 sources**, with all preceding 338 unchanged, and four successful commands.
All **39 reported case trajectories**, 54 endpoint frames, exact serialized
kernels and exported-model replays pass. Independent float64 contraction
differs by at most `1.35e-6` in normalized output. The check record and
[audit](evidence/coronary-feature-audit.json) bind the initializer, source
snapshots, normalization, reports, optimizer counters and model artifacts.
The audit independently recomputes ordinary spatial weights, every reported
field metric and loss, endpoint coefficients, exact kernel/field replay and
float64 response contraction. It records which parameter scalars changed.
The 18 existing operator checks include the 132-scalar gradient check.

Training errors do not establish accuracy on new anatomy or waveforms.
Physical unit/time provenance, full-volume native response inference,
intervention generalization, conservative stateful circulation feedback and
patient/FFR validation remain unfinished. No new Rust or GPU execution is
claimed for these Python fitting changes.

## Reproduction and backup

Restore the private releases, including the frozen head fit, then use fresh
output directories:

```sh
OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 data/surrogate-3d-validation/environment/reference/bin/python scripts/refine_coronary_features.py --output data/new-feature-fit --steps 300 --report-every 25
OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 data/surrogate-3d-validation/environment/reference/bin/python scripts/validate_coronary_refinement.py --root data/new-feature-fit --output data/new-feature-audit
```

The [private release](https://github.com/lhemerly/heart/releases/tag/coronary-feature-fit-2026-10-26)
backs up both the head-fitting and nonlinear-refinement artifacts: all model
records and predictions, QR factors, frozen feature arrays, exact sources,
contracts, smoke/full runs and independent audit logs.
