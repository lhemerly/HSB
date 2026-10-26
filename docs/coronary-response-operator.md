# Geometry-conditioned coronary response operator

The new shared research model fits all three training anatomies below 20% global
velocity error, improving on the preceding shared model. Regional errors still
reach 51.828%, so it is **not accepted**. No validation or reserved evaluation
field assets were opened. The prototype has no Rust/service integration or new
native GPU evidence; it does not complete the unsteady 3D solver requirement.

## Isolated representation

[The response module](../scripts/coronary_response_operator.py) separates
geometry encoding from boundary-history contraction. A 64-wide, four-processor
MeshGraphNet receives the existing 21 geometry channels plus relative source
step interval, with the same eight edge channels and send-only boundary graph.
It contains no measured interior fields, region labels, case ID, phase index,
inlet pressure, outlet flow or true initial state.

Two shared MLP heads produce:

- A six-term, four-output response at each interior node. The six conditions
  are normalized inlet mean speed at three history samples and its signed
  square, `q * abs(q)`, at those samples.
- A three-history, four-output response for each interior/outlet pair, using
  the two geometry embeddings and that port's existing edge descriptors.
  Conditions are outlet pressures minus the area-weighted reference pressure
  at each corresponding history sample.

Predictions sum the products of these geometry-dependent coefficients and
conditions. Kernels can be reused for successive conditions on the same graph.
Outputs use the existing training-only velocity/pressure scales and the
existing distance-weighted outlet pressure baseline. The response has no free
constant term: zero inlet-flow history and equal outlet pressures give exactly
zero normalized correction. A common time-dependent pressure offset cancels
from conditioning. These properties do not establish Navier–Stokes dynamics,
mass/energy conservation, correct wall behavior or long-time memory.

The versioned export includes the ordinary MeshGraphNet geometry record, two
ordinary MLP records, history count, pressure-gauge convention and flow-basis
identifier. Loading verifies shapes and exact coefficient/metadata round trips.
Preparation requires one geometry edge per interior/outlet pair and bounds the
sample to 8,192 interior nodes and 31 outlets. It is a research interface;
native coefficient construction/contraction, full-volume preparation, cache
invalidation through twin revisions and physical circulation coupling remain
future integration work.

## Frozen experiment and outcome

[Training](../scripts/train_coronary_response.py) starts from random coefficients,
with zero final response layers. No prior selected neural weights are loaded.
The model has **205,028 parameters**. Normalization and regional loss weights
use only the same admitted training cases 0136, 0140 and 0139. Their 2,048 sampled
interior nodes, 18 target frames, regions and declared unit conventions remain
unchanged. Source units and physical timestamps remain unverified.

Every update uses a full trajectory for one anatomy. Case order is shuffled in
complete three-case cycles, using seed 20261026. The run uses 3,000 Adam updates,
gradient clipping at 1 and a cosine learning rate from 0.001 to 0.0001. Reports
occur every 250 updates, including the initial zero-response baseline. Selection
uses minimum mean training loss; it selects update **3,000**, score
**0.038728009690438416**. Model SHA-256:
`219d9598ce35c6e55738bab985b889f1e9ccebde11601cc7bf74398acdc853ee`.

| Training anatomy | Prior shared model velocity error | Response velocity error | Response pressure-difference error | Worst response regional velocity error |
| --- | ---: | ---: | ---: | ---: |
| 0136 | 30.407% | 18.871% | 8.787% | 31.547% |
| 0140 | 36.797% | 16.693% | 5.794% | 43.014% |
| 0139 | 23.871% | 13.334% | 8.236% | 51.828% |

All values are resubstitution relative L2 errors on training data. The prior
shared model was selected using validation; the new one uses training-only
selection. This experiment changes representation, parameter count and temporal
batching, so the gains are not a controlled attribution to architecture alone.
It says nothing about unseen anatomy, new boundary waveforms or patient accuracy.

The selection is frozen before any optional validation. Only a candidate with
velocity error below 20% and pressure-difference error below 30% **globally and
in every training region** may open validation fields. The selected candidate
fails the regional velocity condition. The original validation thresholds and
baseline comparisons are unchanged, and reserved case 0143 remains unacquired.

The archived loss-scale floor is unchanged at 10% of the global training RMS.
It reduces the relative weight of several low-flow regions: 0140 `lad1` retains
26.3%, and 0139 `rca2`/`rca3` retain 25.8%/15.1%, of their uncapped relative-error
weight. The [archived floor diagnostic](https://github.com/lhemerly/heart/releases/tag/coronary-response-2026-10-26)
binds this calculation to the original statistics. This motivates a controlled
stronger regional-weighting experiment; it does not prove that the floor causes
the remaining error. Acceptance thresholds must remain unchanged.

## Verification

The [final check record](evidence/coronary-response-checks.json) pins **329 sources**,
with all preceding 326 unchanged. It records four successful commands and one
preserved auditor failure, including the completed 590.698-second training run.
The [corrected audit](evidence/coronary-response-audit.json) took 2.735 seconds and
passes:

- 18 equation/guard checks, including reverse-mode finite-difference checking
  of all 132 scalar contraction inputs, zero response, pressure-offset symmetry,
  condition/target exclusion from geometry, cache equivalence and unknown
  metadata rejection.
- Independent global/regional metrics, training loss and gate decisions at all
  13 reports (39 case trajectories), schedules, normalization, loss weights and
  selection. The frozen selected model exactly replays all 54 training frames.
- Independent serialized geometry evaluation (19 stages per anatomy), exact
  equality of both coefficient arrays, and a separate float64 contraction with
  maximum normalized discrepancies of 1.56e-6, 5.92e-7 and 1.31e-6. Ten repeated
  cached contractions per case reproduce exactly.

The initial auditor used a non-contiguous transpose for serialized MLP weights.
On the learned model, that chose a different CPU GEMM reduction order: 146 of
49,152 flow coefficients differed by at most 1.1920929e-7 in the first case.
Materializing the same contiguous layout used by `nn.Linear` restores exact
equality. No model coefficients or tolerances changed. The failed log, original
auditor snapshot, layout diagnostic and corrected auditor hashes are preserved.
The auditor is recorded but never executed by training; all training runtime
sources still match their original hashes.

Cached CPU contraction averaged **0.238–0.255 ms for all 18 sampled frames in one
batch** over ten repetitions. This excludes geometry preparation, neural kernel
construction, unit conversion, readback, full-volume fields and circulation.
It is neither an end-to-end latency result nor a native/GPU benchmark.

After restoring the private artifacts and recorded Python environment, use new
output paths:

```bash
data/surrogate-3d-validation/environment/reference/bin/python \
  scripts/train_coronary_response.py \
  --output /tmp/heart-response-replay --steps 3000 --report-every 250
data/surrogate-3d-validation/environment/reference/bin/python \
  scripts/validate_coronary_response.py \
  --root /tmp/heart-response-replay --output /tmp/heart-response-audit
```

The [private response checkpoint](https://github.com/lhemerly/heart/releases/tag/coronary-response-2026-10-26)
preserves the smoke/full runs, all prediction reports, source snapshots, selected
model, kernels and successful/failed checks. No new dependencies were installed.
