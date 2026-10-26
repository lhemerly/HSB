# Region-aware coronary training

The training objective now gives explicit weight to the publisher-selected
coronary regions identified by the preceding audit. The model still receives
only geometry and boundary histories. Region selections and their field-derived
loss scales are training/evaluation metadata and are never inference inputs.

## Objective and selection

`coronary_region_objective.py` isolates selection binding, training weights and
validation criteria from the neural operator. `--regions` enables it in
`train_coronary_boundary.py`; omitting the option preserves the previous loss and
selection behavior. Model architecture, features, normalization and coefficient
format are unchanged.

Each training case uses half the original global volume-weighted four-channel
MSE plus half the mean regional error. Within a region, velocity errors are
scaled by that training region's velocity component RMS, and pressure errors by
the RMS pressure difference from the supplied outlet-area-weighted reference.
Both scales use training frames only. A fixed floor of 10% of the corresponding
global training scale prevents nearly stagnant or constant-pressure regions from
creating unbounded weights. Regions may overlap; each supplied region receives
an equal contribution to its case's regional half. Cases retain equal random
sampling probability. All fitted statistics and per-node/channel weights are
saved with hashes.

Validation selection minimizes half the original global normalized MSE plus
half the mean regional `(3 * velocity_relative_L2^2 +
pressure_difference_relative_L2^2) / 4`. Validation targets define these error
metrics; they do not fit inference normalization or training weights. Selection
includes the zero-residual baseline. The unchanged global 20% velocity and 30%
pressure-difference gates, and the requirement to beat all recorded baselines,
remain mandatory. Every supplied validation region must also meet the same
relative-error thresholds and baseline comparisons. A global or regional failure
rejects the candidate.

These choices address a specific objective imbalance, not geometric coverage,
long-term fluid memory, conservation or clinical validity. Supplied source labels
are not independent anatomical certification; current regional errors are based
on the existing interior sample, not full-volume region quadrature.

## Verification

Sixteen analytic/guard checks include independent dimensional-loss and gradient
comparisons, preservation of global loss, pressure-gauge and rotation invariance,
training-only scale guards, zero-signal handling and both directions of the
combined acceptance gate. All inference and normalization functions retain their
previous syntax trees, and all 54 validation frames from three historical fits
replay exactly. Deliberately poisoned regional metadata does not change inference.

A one-update smoke run completes fitting, export, selection and independent
audit. It selects the untrained baseline and is a pipeline check only. The full
fit and its independent audit are recorded separately below. The auditor
independently recomputes training scales, effective weights, baseline errors,
regional acceptance and the selected validation objective.

## Full fit and native inference

The 4,000-update experiment selects its final update. It still fails both global
and regional acceptance. Regional errors beat the recorded regional baselines,
but global velocity error also loses to the mesh-distance-direction baseline
(71.512%). An earlier version of this narrative incorrectly said that both
scopes beat every baseline; the frozen evaluation correctly records the global
baseline gate as false.

| Validation scope | Velocity relative L2 | Pressure-difference relative L2 | Pressure RMSE, declared Pa |
| --- | ---: | ---: | ---: |
| Whole interior sample | 72.194% | 63.359% | 614.400 |
| Published `rca0` region | 99.617% | 92.352% | 1,467.394 |

Training-case global velocity errors are 23.9–36.8%. The eleven training-region
velocity errors span 20.8–64.3%, and their pressure-difference errors span
6.7–13.3%. Training accuracy therefore still needs improvement as well as
cross-geometry generalization. This is not an accepted trained solver. No
reserved evaluation data was acquired or opened.

The frozen model SHA-256 is
`94e4f731f8b745c6437852944f09d280a1a9fd9def836e5ff7588a465141c807`.
Independent audit verifies training-only scales and weights, exact coefficient
reload, selection, global and regional metrics/gates, query-order independence,
label-free inference and the tested rigid motion. The time-dependent pressure
offset residual is below `1.3e-14` in normalized units.

The [training check record](evidence/coronary-objective-checks.json) pins **315
sources**, with 311 preceding sources unchanged, two changed and two added. It
records three successful full-training/audit commands and binds the analytic and
smoke checks. Training took 789.9 seconds on the current CPU setup; this is not
inference latency.

The separate [native record](evidence/coronary-objective-native.json) runs the
existing verified `mgn_inference` executable on the exact selected coefficients
and one exported validation frame. **All 19 normalized stages** pass on CPU and
RX 6600 XT Vulkan, with maximum stage relative L2 differences below `2.5e-7` and
three exact untraced repeats per backend. Median inference, including graph
upload/readback, is **563.2 ms CPU / 69.3 ms GPU** for 2,056 graph nodes and
40,614 directed edges. This is one 2,048-interior-node sample plus eight port
anchors. It is not full-volume performance, native geometry preparation, all
time-frame parity, physical-field accuracy or a complete coupled phase.

The native comparator uses a new manifest adding only edge counts derived from
the exported graph; all reference trace bytes and the original manifest remain
preserved. No Rust source change, Cargo build or full-workspace rerun is claimed.
The earlier conditioning source checkpoint
[passed hosted CI](https://github.com/lhemerly/heart/actions/runs/40301582262).

## Reproduction and remaining work

```sh
PY=data/surrogate-3d-validation/environment/reference/bin/python
$PY scripts/train_coronary_boundary.py \
  --manifest scripts/coronary-boundary-admitted-assets.json \
  --output data/coronary-region-objective-validation/reproduction \
  --hidden 64 --processors 4 --steps 4000 --validate-every 500 \
  --coordinate-frame inlet_outlet --directions \
  --port-features data/coronary-boundary-model-validation/port-features \
  --regions data/coronary-regional-validation/regions
$PY scripts/audit_coronary_fit.py \
  --fit data/coronary-region-objective-validation/reproduction \
  --output data/coronary-region-objective-validation/reproduction-audit
```

Use new output directories and restore earlier inputs from the private release
manifests in the [checkpoint](checkpoint-current.md). Exact historical fits keep
their original scripts and dependency copies. Their quality results are not
relabelled under the new, stricter selection policy.

Further work must address the remaining training error, geometry coverage and
physical constraints, followed by frozen independent evaluation, full native
feature preparation, physical units/timing and 0D/1D/3D feedback. API and public
dataset deployment remain separate unfinished requirements.

A metadata-only search also examined
[AngioFlow](https://huggingface.co/datasets/whding123/AngioFlow),
[a gated transient dataset](https://huggingface.co/datasets/yiyings/transient-dataset)
and [Aneumo](https://huggingface.co/datasets/SAIS-Life-Science/Aneumo). None was
admitted to training: the pinned records leave license, access or physical-input
contracts unresolved for this use. A
[stented-bifurcation experimental benchmark](https://doi.org/10.6084/m9.figshare.5697031.v2)
may support later independent velocity validation. Only public metadata was
saved; no access terms were accepted and no new field measurements were opened.
