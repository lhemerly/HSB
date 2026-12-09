# Full-batch spatial decoder refinement

Both spatial response decoders have completed a fixed 500-call full-batch
L-BFGS refinement. Their ordinary training objectives improve by only
1.62–1.75%. **Both still fail regional velocity acceptance**; validation and
reserved evaluation remain closed. The inference architecture, input features,
normalization, frozen base model and scientific gates are unchanged.

## Contract

Each arm starts from its own frozen endpoint of the
[matched 3,000-update comparison](coronary-spatial-fit.md). Only the 84,516
residual-decoder parameters are eligible for optimization. All 205,028 original
model parameters remain frozen. Geometry contexts are regenerated and compared
exactly with the preceding stored arrays before training.

The separate `refine_coronary_spatial.py` runner accumulates the ordinary loss
and gradients equally over all three complete training trajectories. Computation
uses float32 parameters, targets and weights, with the existing global/regional
objective and 10% scale floor. It uses PyTorch L-BFGS with learning rate 1,
history size 20, one inner iteration per call, maximum-evaluation setting 8,
gradient/change tolerances `1e-9`/`1e-12`, and strong-Wolfe line search. Every
closure clears residual gradients and verifies that base gradients stay absent.

There are 500 optimizer calls per arm, with reports every 50 calls. Only fixed
final endpoints are eligible for selection. Among training-gate passers, the
lowest ordinary score would select one frozen validation candidate; if neither
passes, the lowest score is retained as a rejected diagnostic. No intermediate
report is selected and no validation-driven tuning occurs in this experiment.

## Results

| Training measurement | Plain before | Plain after | Fourier before | Fourier after |
| --- | ---: | ---: | ---: | ---: |
| Ordinary objective | 0.0172457 | 0.0169664 | 0.0135365 | 0.0133003 |
| 0136 global velocity relative L2 | 13.880% | 13.799% | 12.668% | 12.605% |
| 0140 global velocity relative L2 | 13.279% | 13.234% | 12.465% | 12.412% |
| 0139 global velocity relative L2 | 9.777% | 9.713% | 8.877% | 8.803% |
| Worst regional velocity relative L2 | 37.036% | 37.001% | 34.375% | 34.143% |
| Maximum global/regional pressure-difference relative L2 | 7.982% | 7.568% | 5.275% | 5.146% |
| All training gates pass | No | No | No | No |

The plain and Fourier arms use 1,038 and 1,041 closure evaluations respectively,
with 500 optimizer iterations each. The fixed run changes 66,200 plain and
82,979 Fourier residual parameter scalars; no base parameter changes. The
Fourier model is retained as the rejected endpoint, with SHA-256
`93d868bd73bf0195208482982d3f69d47313a40c7960293449b9118794887873`.

These are training fits on 2,048 interior points per known geometry. They do not
establish complete-volume accuracy, unseen-anatomy performance, intervention
generalization or physiological validity. Physical units and timestamps remain
unverified, as recorded in the original reference contract.

## Verification

The [check record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/coronary-spatial-refinement-checks.json) pins
**345 sources**, with all preceding 343 unchanged, and four successful commands.
It records 12 new optimizer checks, including 24 scalar finite-difference
comparisons on unequal-length trajectories, with maximum gradient discrepancy
`1.45e-12` in the float64 analytic fixture. Those analytic calculations do not
change the float32 training precision. The 59 spatial and 18 operator checks
also pass.

The [independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/coronary-spatial-refinement-audit.json) verifies
all **66 reported case trajectories**, ordinary losses, regional metrics,
optimizer counters, selection, unchanged base parameters and exact initial and
exported endpoint replay. The independent serialized kernels match exactly;
separate float64 contraction differs by at most `1.67e-6` in normalized units.
The training command takes 124.76 seconds and the audit 8.86 seconds on the
recorded four-thread CPU environment. These are workflow times, not inference
latency. The two-call smoke run and its independent audit are preserved too.

## Input-conditioning diagnostic

A separate training-input-only diagnostic checks the six shared flow columns
and the three shared outlet-pressure lag columns. It weights cases equally and,
for pressure, also averages over each case's outlets. Independent scalar
condition reconstruction exactly matches the saved float32 boundary inputs.
The [diagnostic audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/coronary-spatial-refinement-conditioning.json)
uses scalar `math.fsum` Gram entries, SciPy `gesvd` singular values and `evr`
eigensystems to check the NumPy results.

| Design condition number | Flow basis | Pressure lag basis |
| --- | ---: | ---: |
| Raw shared columns | 30.739 | 4.391 |
| RMS-scaled columns | 21.804 | 4.380 |
| Diagnostic invertible whitened coordinates | 1.000 | 1.000 |

The diagnostic coordinate roundtrip preserves authored predictions to within
`1.78e-15`. It changes no model coefficients, loss weights or field predictions.
The shared bases are only moderately ill-conditioned; this does not establish
them as the main cause of the slow refinement. The diagnostic also does not
measure the full spatial-decoder Jacobian or correlations between different
outlets. No whitening-based training result is claimed.

## Artifacts and remaining work

Artifacts are under `data/coronary-spatial-refinement-validation/`, including
both initial/final models, all reported predictions, source snapshots, counters,
smoke/full logs and the diagnostic with its independent verifier. They are
preserved in the private [refinement release](https://github.com/lhemerly/heart/releases/tag/coronary-spatial-refinement-2026-10-26).

The subsequent [direct final-layer solve](coronary-spatial-heads.md) now records
that experiment under the same ordinary objective and regional gates. It
improves the fit modestly but remains rejected; it does not by itself prove
regional infeasibility of the frozen feature space. An accepted
unsteady model, verified physical provenance, full-volume native execution and
conservative stateful 0D/1D/3D integration remain required by the specification.
No new Rust, Cargo, hardware or complete-system acceptance is claimed here.
