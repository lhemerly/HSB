# Coronary region diagnostics

Whole-volume error does not adequately describe coronary prediction accuracy in
the current public cohort. The existing volume-weighted objective gives little
weight to small coronary regions. A separate preparation and audit now measures
the frozen models on the publisher's explicit region selections. This does not
replace or relax the existing global quality gates.

## Region identity and weighting

The four admitted projects contain twelve `*_ROI.vtu` files. Preparation reads
only their geometry, `GlobalNodeID` and `GlobalElementID`, verifies their IDs and
tetrahedral connectivity against the admitted parent volume, and retains each
source file and its archive provenance. Source labels such as `rca0` and `lad0`
are retained verbatim; they are not independently certified anatomical labels.
Regions may overlap and must not be summed as disjoint anatomy.

The publisher wrote these ROI coordinates as Float32. Every ROI coordinate
matches the parent after the explicitly checked Float32 conversion. Physical
weights use the original parent coordinates and selected parent cells; the
rounded ROI is never substituted for the admitted mesh. A strict bounded decoder
handles the files' uncompressed raw-appended UInt64 headers. This follows the
[VTK XML format](https://docs.vtk.org/en/v9.6.1/vtk_file_formats/vtkxml_file_format.html)
and the [writer's UInt64 header convention](https://vtk.org/doc/nightly/release/8.2/html/classvtkXMLWriter.html).

For each region, one quarter of each selected parent tetrahedron's volume is
assigned to its vertices. The existing 2,048 uniformly sampled interior nodes
then receive those restricted lumped volumes. Positive-weight nodes number
25–529 per region. These are sampled regional errors, not full-volume regional
quadrature or new independent patient evidence. No target fields or boundary
waveforms are used to construct the selections or weights.

## Earlier frozen model

The earlier eight-edge-channel fit selected update 3,500 and had global
validation velocity relative L2 error **66.447%**. On the supplied validation
region `0141_H_CORO_KD/rca0`, its error is **153.143%**, with pressure RMSE
**1,449.582 declared Pa** and pressure-difference relative L2 **91.231%**.
The region contains 342 sampled nodes but only **0.883% of parent volume** and
**0.868% of the existing global nodal weight**. Several training regions also
have velocity errors above 100%. The global training errors of 26.2–37.6% hid
substantial local failures.

This is a diagnosis of a rejected model, not a new success criterion. The small
volume and lower regional velocity magnitude reduce those regions' contribution
to the current globally normalized squared-error objective. Region-aware
training and explicit regional acceptance are implemented in the subsequent
[objective experiment](coronary-region-objective.md), which still fails accuracy.

## Corrected full fit

The 4,000-update pressure-offset-invariant fit selects update 2,000. Global
validation velocity relative L2 is **71.089%**, pressure-difference relative L2
is **65.539%**, and pressure RMSE is **635.538 declared Pa**. It beats the recorded
simple baselines but fails the unchanged 20%/30% gates. The frozen model SHA-256 is
`86fa37c65afa6749dcea04a0f1fed83bd51f322f8054d522323b5d897adc743f`.

Its validation `rca0` velocity error is **121.753%**, pressure-difference error
**97.835%**, and pressure RMSE **1,554.518 declared Pa**. Neither model is usable
for coronary prediction. These runs use different feature layouts and selected
updates; their differences do not establish a controlled causal effect.

The independent audit reproduces normalization, coefficients, selection and
metrics. Predictions are exactly independent of query order and the tested
rigid motion. The time-dependent pressure-offset residual is below `1.3e-14`
in normalized units. The correction enforces this necessary physical symmetry;
it does not establish accuracy. The full fit took 812.1 seconds on the current
CPU setup, partly overlapping regional preparation; this is not an inference
latency benchmark.

## Checks and reproduction

The existing native `vtu_import` executable agrees exactly on points,
connectivity and node IDs for all twelve source regions: **36 complete-array
comparisons**. Its binary hash matches the preceding VTU acceptance record.
Twenty-three analytic and rejection checks cover known tetrahedral volumes,
ID remapping, malformed headers and connectivity, weighted metrics, rotations,
time-dependent pressure offsets and undefined relative-error cases. Independent
cross-product volumes and `bincount` accumulation also reproduce all twelve
regions' sampled weights and total selected volumes.

The [check record](evidence/coronary-regions-checks.json) pins **313 source
files**, with all 310 preceding sources unchanged. Two newly collected commands
audit the completed corrected fit and its regional errors. It also binds the
precollected training, regional preparation, analytic checks and historical
regional replay. No new Cargo or GPU test run is claimed.

```sh
PY=data/surrogate-3d-validation/environment/reference/bin/python
$PY scripts/prepare_coronary_regions.py \
  --manifest scripts/coronary-boundary-admitted-assets.json \
  --output data/coronary-regional-validation/regions
$PY scripts/validate_coronary_regions.py \
  --regions data/coronary-regional-validation/regions \
  --output data/coronary-regional-validation/checks
$PY scripts/audit_coronary_regions.py \
  --fit data/coronary-boundary-model-validation/port-fit \
  --regions data/coronary-regional-validation/regions \
  --output data/coronary-regional-validation/port-fit-audit
```

Use `data/coronary-boundary-model-validation/gauge-invariant-fit` and a new
output directory to audit the corrected selection. The subsequent
[region-aware experiment](coronary-region-objective.md) addresses the loss
imbalance while retaining global and regional error checks and the corrected
pressure contract. Broad
geometry generalization and physical constraints remain separate requirements.

These commands require new output directories. Restore input archives and
prepared arrays from the [private backups](checkpoint-current.md), and rebuild
the native example if needed. The regional audit checks frozen selection hashes
and exact replay of every saved validation prediction before reporting errors.
It records both the original training-script hash and the current replay-script
hash, so historical replay is not mistaken for a retraining run.

The reserved coronary evaluation case remains unacquired. Physical unit and
timestamp certification, independent anatomical validation, a usable unsteady
3D solver and complete circulation coupling remain unfinished.
