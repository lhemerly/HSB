# Healthy coronary case and training cohort

The healthy public reference is now connected to the existing response-model
training interfaces through a separate, validated case adapter. The new package
contains native geometry features, boundary conditions, targets and regional
weights as separate artifacts. The original preparation, uniform sample, training
manifest, models and reserved evaluation assets are unchanged.

## Geometry and sampling

The original 2,048-node uniform sample covers all 25 nearest-outlet regions, but
the smallest have only 9 and 11 nodes while the largest has 832. A new geometry-only
sample partitions interior vertices by shortest native tetrahedral-edge distance
to an outflow port. Exact distance ties select the lower port label. Each region
receives a minimum of 32 samples, with the remaining allocation proportional to
remaining population capacity using integer largest remainders. Sampling within
each region is uniform without replacement with a fixed seed.

The resulting sample has **36–553 nodes per region**, still totaling **2,048**.
Global integration weights are lumped nodal tetrahedral volumes divided by each
node's inclusion probability, then normalized. This accounts for the changed
sampling distribution. The unnormalized numerator and denominator estimators are
unbiased under the stated sampling design; their ratio and the resulting field
error metrics are not claimed unbiased or converged. Only interior nodal
quadrature is represented.

These 25 regions are **geometric outlet-distance strata**, with publisher-provided
port names. They are not independently verified anatomical ROIs. A sample floor
improves representation but does not certify accuracy in each branch. Regions
and target arrays affect loss/metrics only, never inference features.

The geometry contract is saved before opening CFD targets or boundary traces.
The existing native exporter supplies full-volume port distances, local gradients
at the new sample and a new mesh-Voronoi quotient. All 82 invariant graph and
port-path files remain exact against the preceding native audit. The new quotient
has **18,200 directed edges**; adding boundary anchors produces **71,448 edges**
and **2,074 nodes** in the response graph, with 22 node and 8 edge channels.
Nearest-wall descriptors use the nearest wall **vertex**, not exact triangle
distance or a physical wall normal.

## Standard data interfaces

[`coronary_case_data.py`](../scripts/coronary_case_data.py) separates:

- `Geometry`: copied, validated read-only arrays with node/port identities, positive
  integration weights, symmetric unique mesh edges, geometry distances/directions
  and declared source time spacing.
- `build_inputs`: geometry and explicit inlet flow/outlet pressure histories only;
  it constructs the canonical geometric frame and the existing operator's inputs.
- `attach_targets`: an explicit training-only operation with node/time identity
  checks and independently supplied regional weights.
- `load_case`: inference inputs by default; training targets require an explicit
  flag. The input-only path succeeds even when the target file is unavailable or
  invalid, because it does not open it.

The new preparation streams all **201** published pressure/velocity frame pairs
into the separate sampled target artifact. Six native field witnesses match the
new sample exactly at source steps 10020, 10520 and 11020. Six nodes overlap the
old uniform sample and match exactly over all 201 frames. Native full-field
witnessing covers those three snapshots, not every full-volume frame. The
original boundary traces are preserved under explicit declared conversions.
Physical units and timestamp provenance remain unverified.

[`coronary_training_cohort.py`](../scripts/coronary_training_cohort.py) binds the
three existing training cases and the healthy package in a new frozen contract.
It loads training cases only, fits normalization from those cases, and attaches
the existing response graph, three-sample boundary history, normalized target
and regional loss interfaces. Case identity/digest/split checks precede target
loading. It leaves the older source-fit and manifests intact.

| Training case | Usable frames | Regions |
| --- | ---: | ---: |
| 0136_H_CORO_KD | 18 | 3 published selections |
| 0140_H_CORO_KD | 18 | 3 published selections |
| 0139_H_CORO_KD | 18 | 5 published selections |
| 0066_H_CORO_H | 199 | 25 geometric strata |

The cohort has **253 usable frames** and **36 regional selections**. Cases retain
equal weight despite different frame counts. The existing half-global,
half-equal-region loss and training-only RMS floors remain unchanged. Every case
and region must still pass velocity relative L2 < 0.2 and pressure-difference
relative L2 < 0.3 before a future frozen-candidate validation stage. The loader
does not open validation or reserved evaluation cases.

The [periodic-reference admission contract](coronary-periodic-reference-contract.md) is a separate opt-in path. It rejects this case on its failed closure checks without changing this training package or its historic loader.

## Evidence

The [check record](evidence/healthy-coronary-case-checks.json) pins **380 sources**,
with all preceding **373 unchanged**, and eight successful commands. It includes:

- 38 authored interface, guard, coordinate-frame, pressure-gauge and sampling
  checks, including exhaustive inclusion-weighted integrals over a small example.
- 18 unchanged response-operator regression checks.
- 17 independent real-case audit groups: stratification and probabilities, a
  cross-product volume calculation, brute-force nearest-wall distances, SciPy
  sample distances, predecessor certificates, quotient topology, NumPy SVD
  gradients, field witnesses and boundary conditions.
- 11 cohort audit groups, including split/source/digest rejection before target
  loading, exact normalization/loss replay and all four global/36 regional
  zero-response baseline gates remaining closed.

The [real-case audit](evidence/healthy-coronary-case-audit.json) finds maximum
sampled gradient disagreement **1.488e-14**. A deliberately untrained model with latent width 8 and
one processor runs all 199 healthy training frames forward and backward
with finite nonzero gradients, exact coefficient roundtrip and independently
reconstructed kernels. Independent f64 boundary contraction agrees within
**2.005e-5** in normalized channels. This is an interface/numerical smoke check,
not a model fit or an accuracy result.

No Rust implementation changed and no new Cargo or GPU run is claimed. The
preceding two-toolchain workspace and native graph evidence remains frozen.
The latest actually trained model remains rejected; this module does not change
that decision or open the reserved evaluation assets.

## Reproduction

From the repository root with the pinned reference Python environment. After
restoring release assets, also restore the exact historical admission executable
required by the legacy loader. Its [preservation receipt](evidence/healthy-coronary-case-native-restore.json)
binds it to the frozen native admission record; this binary is now included in
the private artifacts instead of relying on an excluded build cache.

```sh
mkdir -p target/release/examples
cp -p data/healthy-case-validation/historical-native-witness/coronary_boundary_reference target/release/examples/coronary_boundary_reference
```

Then prepare the new case and cohort:

```sh
OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 \
  data/surrogate-3d-validation/environment/reference/bin/python \
  scripts/prepare_healthy_coronary_case.py --output NEW_CASE_DIRECTORY

OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 \
  data/surrogate-3d-validation/environment/reference/bin/python \
  scripts/coronary_training_cohort.py \
  --healthy NEW_CASE_DIRECTORY --output NEW_COHORT_DIRECTORY
```

A model trainer consumes the resulting cohort through:

```python
cases, normalization = coronary_training_cohort.load_cohort("NEW_COHORT_DIRECTORY/cohort.json")
coronary_training_cohort.attach_training(cases, normalization)
# Each case now exposes response_graph, response_conditions, target and loss_weight.
```

The [cohort contract](evidence/healthy-coronary-case-cohort.json),
[cohort audit](evidence/healthy-coronary-case-cohort-audit.json) and
[preparation record](evidence/healthy-coronary-case-preparation.json) bind the
inputs and outputs. Private release assets preserve the source snapshots,
contracts, sampled fields/features, full native graph/path witnesses, models used
only for smoke checks, baseline predictions and logs. The larger healthy source
archives remain in earlier private releases. Model fitting/generalization,
physical unit/time verification, clinical acceptance and native/API integration
of an accepted unsteady 3D solver remain pending.

The [private artifact manifest](evidence/healthy-coronary-case-archive.json)
adds 939 files (494,496,235 raw bytes), including the preserved historical native
executable. The 341,271,282-byte compressed archive has SHA-256
`08f3f85c1a6bf7100925dd9ad47d1ec7e1fbcfa0e674740212825b2fc2df9b16`.
[Complete backup coverage](evidence/healthy-coronary-case-backup-coverage.json)
verifies 9,625 validation files against 38 manifests; remote asset verification
is kept separately and binds the final commit.
