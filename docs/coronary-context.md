# Bounded geometry context for coronary boundary anchors

The research graph can now return latent interior features to boundary anchors.
This addresses a specific information restriction: the previous anchors send to
the entire sampled volume but receive no interior messages. Their latent states
therefore cannot summarize surrounding geometry. The new path lets an anchor
gather local geometry and supplied boundary context in one processor, then send
that summary to interior nodes in the next processor.

This is a neural graph connection, not physical pressure/flow feedback, a
conservation law, or an accepted 3D solver. No measured interior field, ROI
selection, regional weight, initial CFD state or phase index becomes an inference
input. The existing model-quality gates remain mandatory.

## Interface and bounds

`scripts/coronary_context_graph.py` isolates configuration admission, edge
construction and port descriptors. `train_coronary_boundary.py` accepts
`--boundary-context local_return --return-neighbors 256`. The selected mode and
neighbor budget are serialized in `normalization.json` and bound by the frozen
selection/configuration hashes. Missing metadata retains `send_only` for exact
historical replay. Unknown modes, unexpected configuration keys, non-integer or
out-of-range budgets, and invalid distances are rejected.

Every existing anchor-to-interior edge is retained. Each anchor additionally
receives from up to the requested number of sampled interior nodes, selected by
its already-verified tetrahedral-edge geodesic distance. Equal distances break
ties by stable sample index. The budget is 1–1,024; sample size is at most 8,192
and port count at most 32. Small samples cap the requested budget at their size.
The combined graph still enforces the existing native 1,024-incoming-message
bound. There are no self-loops, duplicate edges or new node types.

Return-edge displacements follow the same sender-minus-receiver convention as
all other edges. Their additional distance and gradient describe the attached
port at the interior endpoint. The gradient remains directed away from that
port in either message direction; it is not a velocity or a message-direction
vector. Mesh edges retain zero additional port descriptors. Node features,
network architecture, coefficients, pressure-gauge convention and the regional
objective are otherwise unchanged.

## Checked behavior

Twenty-three focused checks cover independent expected edge sets, stable ties,
determinism, size and indegree bounds, configuration/distance rejection,
descriptor orientation and exclusion of field labels/region metadata. A
controlled perturbation of one interior geometric feature leaves the original
anchors unchanged. With return edges it changes an anchor after one processor
and a remote interior latent state after two. This verifies information flow;
it does not demonstrate improved field accuracy.

The sixteen objective/gradient/gate regression checks pass. All **72 validation
frames from four frozen historical fits replay exactly**, including both pressure
layouts and the earlier four-edge-channel model. A one-update smoke run completes
training, export and independent audit, including independently enumerated
return edges and port descriptors. It selects the untrained baseline and is a
pipeline check only.

## Full experiment

The full 4,000-update experiment completed in 790.3 seconds. It uses the same admitted cohort,
training seed, 64-channel/four-processor architecture, 177,924 parameters,
normalization scales, regional objective, frame sampling and learning-rate
schedule as the preceding region-aware experiment. Only the bounded return
topology changes the forward computation. The comparison is recorded in
`data/coronary-context-validation/experiment-contract.json`.

The minimum-score selection is update **2,500**, with model SHA-256
`88da13de8af09c518c67d1c6f9bb681cc003cc9cc5d8df57492389a57d211dee`.
Both global and regional acceptance still fail:

| Selected fit / validation scope | Velocity relative L2 | Pressure-difference relative L2 | Pressure RMSE, declared Pa |
| --- | ---: | ---: | ---: |
| Previous send-only / whole sample | 72.194% | 63.359% | 614.400 |
| Local return / whole sample | 72.630% | 66.109% | 641.063 |
| Previous send-only / published `rca0` | 99.617% | 92.352% | 1,467.394 |
| Local return / published `rca0` | 93.624% | 91.134% | 1,448.044 |

The balanced validation score is **1.435674**, versus **1.425442** for the
previous selection; lower is better. The regional improvement does not offset
the global regression. Global velocity also loses to the geometric-direction
baseline (71.512%), and both 20% velocity / 30% pressure-difference thresholds
fail. Training-case global velocity errors remain 35.3–39.0%. The new option is
therefore an unsuccessful research candidate, and the default graph remains
send-only. No reserved evaluation data was acquired or opened.

The [check record](evidence/coronary-context-checks.json) pins **317 sources**:
312 preceding sources unchanged, three updated, and two added. All three
full-training/global-audit/regional-audit commands complete successfully, with
the focused and smoke records bound separately. The audit verifies training-only
normalization and objective weights, independently constructed topology and
descriptors, exact coefficient reload, selection, metrics and unchanged quality
gates. Reversed query order and inference without field labels reproduce
exactly. The tested rigid motion gives zero difference; time-dependent pressure
offset residual is below `1.3e-14` normalized units. Passing these checks does
not change the failed model-quality decision.

The separate [native record](evidence/coronary-context-native.json) passes all
**19 normalized stages on CPU and RX 6600 XT Vulkan** for one exported validation
frame, with three exact untraced repeats per backend. Maximum stage relative L2
differences are below `2.5e-7`. The graph has 2,056 nodes and 42,662 directed
edges, including 256 returns per port. Median inference including graph
upload/readback is **960.6 ms CPU / 129.9 ms GPU**. The preceding send-only
sample measured 563.2 / 69.3 ms. These observations use different selected
weights and are not a broad hardware benchmark. The native reducer pads to the
maximum incoming degree, so the new port degree also increases reduction work.

This uses the existing verified native executable. No Rust change, Cargo build
or full-workspace rerun is claimed. As before, the exported graph is prepared in
Python, source unit/time contracts are unresolved, and one-frame normalized
parity does not establish all-frame/full-volume accuracy, native preparation or
complete coupled-phase performance. The 85 ms acceptance concerns only ordinary
geometric bypass, not this model.

## Reproduction and remaining scope

```sh
PY=data/surrogate-3d-validation/environment/reference/bin/python
$PY scripts/train_coronary_boundary.py \
  --manifest scripts/coronary-boundary-admitted-assets.json \
  --output data/coronary-context-validation/reproduction \
  --hidden 64 --processors 4 --steps 4000 --validate-every 500 \
  --coordinate-frame inlet_outlet --directions \
  --port-features data/coronary-boundary-model-validation/port-features \
  --regions data/coronary-regional-validation/regions \
  --boundary-context local_return --return-neighbors 256
$PY scripts/audit_coronary_fit.py \
  --fit data/coronary-context-validation/reproduction \
  --output data/coronary-context-validation/reproduction-audit
```

Restore required inputs using the [private checkpoint](checkpoint-current.md)
and use new output directories. The physical unit and timestamp contracts remain
unverified. Full-volume/native geometry preparation, reliable cross-anatomy and
intervention accuracy, an untouched evaluation, and conservative 0D/1D/3D
time-stage feedback remain required. Region selections are publisher labels,
not independent anatomical certification. The graph is a bounded sample and
does not establish resolution-independent behavior.
