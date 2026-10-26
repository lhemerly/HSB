# Coronary representation diagnostics

The current conditional model has substantial fitting error even on training
anatomies. A fixed additional 600 updates per anatomy reduces it, but does not
establish a usable surrogate. These experiments isolate temporal response and
per-anatomy fitting without loading validation or reserved evaluation fields.
They do not produce a transferable candidate or change any acceptance gate.

## Fixed experiment

The source is the frozen region-objective selection, model SHA-256
`94e4f731f8b745c6437852944f09d280a1a9fd9def836e5ff7588a465141c807`.
It was previously selected using validation; this diagnostic is not an
independent holdout study. Its normalization, admitted geometry, pressure-offset
invariance, 28 node channels, eight edge channels, send-only topology and
177,924-parameter architecture are unchanged.

Only training cases 0136, 0140 and 0139 are opened. Each has 2,048 sampled interior
nodes and 18 target frames (source indices 2–19). Geometry, target/condition
arrays, regional selections and prior native admission are hash-bound to the
source fit. Units and physical timestamps remain declared and unverified.

[The diagnostic script](../scripts/diagnose_coronary_representation.py) performs:

1. A separate linear response fit at every sampled spatial point, using current
   inlet flow, three inlet-flow samples, or the same complete boundary history
   available to the GNN. Inlet flow is expressed as mean speed using its fixed
   port area. Intercepts are unpenalized; the ridge penalty is fixed
   at `0.001 × number of fitted frames`. Predictor means/scales use fitted rows
   only. Six disjoint folds each withhold three consecutive target frames.
2. Volume-weighted temporal singular-value diagnostics, explicitly using labels.
3. Independent specialization of the same initial neural model to each training
   anatomy. Each receives exactly 600 Adam updates, shuffled complete frame
   cycles, seed 20261026, gradient clipping at 1, and a cosine learning rate from
   0.0003 to 0.00003. The archived half-global/half-regional loss weights are
   recomputed and matched exactly. Final update 600 is retained without model
   selection. Progress is recorded every 200 updates.

The experiment contract is written before opening training targets. Current
source and initial artifact hashes are checked again on completion. The prior
fits and all failed acceptance decisions remain frozen.

## Observations

All errors below are relative L2 percentages, not clinical accuracy estimates.

| Training anatomy | Shared model velocity error | Specialized velocity error | Pressure-difference error before → after | Worst specialized regional velocity error |
| --- | ---: | ---: | ---: | ---: |
| 0136 | 30.407% | 25.258% | 11.238% → 8.564% | 34.675% |
| 0140 | 36.797% | 29.597% | 12.619% → 10.157% | 47.508% |
| 0139 | 23.871% | 19.014% | 10.101% → 7.739% | 54.991% |

These are resubstitution errors over all training frames, including frames used
for the additional optimization. Even where a global error falls below 20%,
the regional errors remain high. No validation or independent-patient claim
follows, and 600 updates do not prove an architectural capacity limit.

| Training anatomy | Inlet-history linear fit, known frames | Inlet-history withheld blocks | Full boundary-history fit, known frames | Full boundary-history withheld blocks |
| --- | ---: | ---: | ---: | ---: |
| 0136 | 12.848% | 26.002% | 2.898% | 38.068% |
| 0140 | 11.975% | 22.477% | 3.024% | 38.054% |
| 0139 | 8.836% | 18.640% | 1.902% | 41.048% |

The per-point coefficients use true interior fields on the same anatomy. They
are diagnostic oracles, not geometry-conditioned inference models. The low
known-frame error of the larger boundary design does not survive withheld
blocks: it has more predictors than the 15 fitted frames in each fold. This
does not show that outlet pressure is physically unhelpful, or establish a
minimum achievable error. No penalty or predictor set is selected from these
results. The blocked estimates share anatomy and a single source trajectory;
they do not measure new waveforms or patient transfer.

The evidence motivates a controlled spatial-representation or optimization
experiment before further validation-driven tuning. A geometry-conditioned
response basis is one candidate: the label-dependent rank-three velocity tails
are 13.116%, 11.745% and 8.844%. Those oracle tails do not establish that such a
basis can be predicted from new geometry, or that the current boundary history
is sufficient outside these trajectories. Any follow-up must first improve
training and regional fitting, then pass the unchanged geometry-held-out gates
before the reserved evaluation is opened.

## Verification and reproduction

The [check record](evidence/coronary-representation-checks.json) pins **326
sources**, with all preceding 324 unchanged, and four successful commands. The
[independent audit](evidence/coronary-representation-audit.json) verifies:

- 63 analytic checks, including rank-deficient/underdetermined ridge systems,
  fold coverage, withheld-target isolation, fold-local scaling, pressure-offset
  invariance and rejection of non-training split designs.
- 18 complete prediction arrays against augmented least squares, separate from
  the diagnostic's SVD-filter implementation; independent global/regional error
  reductions and Gram-matrix eigenvalue comparisons.
- Exact initial/final model replay on all 54 case/frames (108 predictions in
  total), frame schedules, coefficient round trips and exact output from the
  separate serialized-coefficient interpreter for one frame per final model
  (19 stages each).

The full diagnostic took **359.207 s**; its audit took **12.496 s** on this host.
The temporal-only preflight and one-update smoke runs and their audits are also
retained. No new Rust, GPU, native full-volume or end-to-end benchmark is claimed.

After restoring the private artifacts and the recorded Python environment:

```bash
data/surrogate-3d-validation/environment/reference/bin/python \
  scripts/diagnose_coronary_representation.py \
  --output /tmp/heart-representation-replay --steps 600
data/surrogate-3d-validation/environment/reference/bin/python \
  scripts/validate_coronary_representation.py \
  --root /tmp/heart-representation-replay \
  --output /tmp/heart-representation-audit.json
```

Both output paths must be new. Wall times may differ. No new dependencies or
outside data access are required. The complete data are preserved in the
[private representation checkpoint](https://github.com/lhemerly/heart/releases/tag/coronary-representation-2026-10-26).
