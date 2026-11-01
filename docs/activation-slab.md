# Native cardiac activation experiment

`hemo-sim activation-slab` runs established svMultiPhysics electrophysiology and
active tissue mechanics through Rust. Select Regazzoni RDQ20-MF, Nash–Panfilov
or Land–Niederer active stress, choose a duration from 1 to 20 ms, and inspect
voltage, calcium, tension and deformation over time in one offline report.
No Python interpreter is needed to run the feature.

The ionic step defaults to **0.01 ms**, independently checked against the
[CEPS-distributed TTP cell reference](native-ttp-reference.md). The tissue and
mechanics step remains 1 ms. This configures an existing native solver option.

This is a **research experiment on one fixed public slab**, not an accepted
contraction model or a full heartbeat. The observed native structural solves hit
their iteration cap without meeting the original relative tolerance. The
report shows those failures explicitly. Reference agreement, process completion
and predictive accuracy are separate results.

## Run

Build Heart and prepare the [pinned native solver/runtime](svmultiphysics-source-build.md).
Use the eleven verified public case files identified by the
[case manifest](evidence/svmultiphysics-electromechanics-reference.json). The
case root must contain both `electromechanics/slab/` and `cep/ttp_parameters/`;
the original relative include paths remain intact. The development fetcher in
[the assessment](native-electromechanics-assessment.md#reproduce) can prepare this
cache in a network-enabled environment.

```sh
cargo build --release -p hemo-sim --locked
target/release/hemo-sim activation-slab \
  --solver /path/to/svmultiphysics \
  --build-record /path/to/native-build/build.json \
  --case-dir /path/to/verified-case-root \
  --runtime-prefix /path/to/openmpi \
  --library-dir /path/to/openmpi/lib \
  --library-dir /path/to/vtk/lib \
  --model Regazzoni --duration-ms 20 --ionic-step-ms 0.01 \
  --output /tmp/heart-activation
```

Open `/tmp/heart-activation/index.html`. The destination must be new. Linux and
a trusted native executable/runtime are required. The build record must match
the pinned pristine source profile and executable hash; the observation-only
diagnostic build is rejected. Native solvers and runtime libraries are separate
dependencies, not bundled release binaries.

`--model` also accepts `NashPanfilov` and `LandNiederer`. The default is
`Regazzoni`; duration defaults to 20 ms. The global step stays at 1 ms;
`--ionic-step-ms` accepts 0.01 (default), 0.1 or 1 ms. The command changes the
selected XML's number of time steps and the two electrical domains' ionic step,
and retains all eleven
original and effective files. Geometry, stimulus, cell parameters, materials,
directional tension weights, separate active-stress ODE settings and solver tolerances remain those of the pinned
case. This initial interface offers model/duration experiments, not a general
case editor.

The report includes a rotatable nodal view with amplified deformation, a time
slider, three selectable fields, spatial minimum/maximum traces and a per-step
structural status table. Native coordinates/displacements in mm are converted
to m in `activation.json`, calcium from mM to µmol/L and active tension from MPa
to Pa. Membrane potential remains in mV. Color ranges stay fixed across time
for the selected field. Spatial ranges are not uncertainty estimates.

`execution.json` records process state separately from `numerical_status`.
`completed_unvalidated` means the process and report completed; it does not
mean structural convergence. Each final step is classified as `converged`,
`iteration_limit` or `unconverged` using the original printed relative tolerance
of 1e-12 and six-iteration cap. Native warnings remain visible in the receipt
and log. A zero command exit means this research workflow completed, including
retention of its numerical failures.

Every native VTU is retained and linked to its hash. Runtime decoding checks
finite selected fields, H8 connectivity, exact reference geometry/order, native
time and positive **reported** Jacobians. With `--ionic-step-ms 1`, it compares all thirteen first-step
fields against the pinned upstream reference using the original field gates.
For other ionic steps, these gates are marked not applicable and field deltas
are retained. The original reference uses a 1 ms ionic step; changing an input
must not appear as a passing regression.
Later time steps have no upstream field reference in this case. Independent
Gauss-point geometry, unit conversion and report-value checks are performed by
the separate development audit; they are not general mechanical validation.

The H8 reader is a separate bounded decoding entrypoint. It does not change
tetrahedral mesh admission, add H8 simulation to Heart's custom solvers, or
accept mixed cells in the existing tetrahedral API.

## Evidence and remaining work

The [current ionic-step audit](evidence/activation-ionic-step-native.json)
checks three 20 ms runs at the 0.01 ms default. Every displayed value matches
native output; all 60 structural steps remain at the iteration limit. The
[validation record](evidence/activation-ionic-step-validation.json) also checks
that explicit original-step mode still passes the thirteen startup field
gates. Changed-step runs correctly retain field deltas with those original
gates marked not applicable. Eleven CLI admission/failure controls and page
logic checks pass; visual browser review remains open.

The [original activation feature audit](evidence/activation-feature-native.json) records
the observed three-model runs: **20 ms / 20 frames per model**, all thirteen
startup field gates passed, and **all 60 structural steps at the iteration
limit**. A separate one-step duration control also completes and preserves its
failed structural status. The [validation record](evidence/activation-feature-validation.json)
binds the runner/source identities and checks. Its Python reader independently checks every
displayed nodal value and conversion, every time/geometry record, all thirteen
first-step field gates, reconstructed H8 Gauss Jacobians, artifact hashes and
the retained stopping failures. The Node check exercises page controls with
DOM/canvas stubs. **Browser appearance and interaction have not been visually
verified.**

The original-step 20 ms Nash–Panfilov run includes negative native total active tension
(minimum approximately -113 Pa). The report retains these values without
clamping; this requires model/protocol assessment before physiological use.

The [CLI controls](evidence/activation-cli-controls.json) reject invalid
durations/models, a missing build record, changed pinned inputs, an existing
destination and a zero-exit native process without output. The final Rust tests
pass (54 `hemo-sim`, 45 `hemo-io`); the three existing ignored tests retain their
original status. Selected-crate Clippy, formatting and Rust 1.88 checks pass.

```sh
python3 scripts/audit_activation_feature.py \
  ../validation/activation-feature-release-v2 /tmp/new-activation-audit.json
node scripts/check_activation_page.cjs \
  ../validation/activation-feature-release-v2/Regazzoni/index.html
python3 scripts/test_activation_feature.py \
  ../validation/activation-feature-release-v2
python3 scripts/audit_activation_feature.py \
  ../validation/activation-ionic-step-release-v2 /tmp/new-ionic-step-audit.json
```

The [local RDQ20-MF comparison](native-electromechanics-assessment.md#independent-local-active-stress-check)
independently checks the Regazzoni tension function at all 4,305 nodes of the
startup. It does not independently validate the native calcium input or wave
propagation. The [stopping diagnosis](native-electromechanics-assessment.md#measured-stopping-behavior)
quantifies default zero corrections and tighter-solve stagnation without
changing failed acceptance gates.

Next are a physically justified stopping contract, independent propagation and
contraction comparisons, spatial/temporal refinement, longer active cycles and
connection to the existing LV/circulation feature. Reviewed anatomy, fibers,
loads, matched physiology, uncertainty and validation for any medical use remain
open. These requirements do not prevent using the bounded research interface
to inspect existing models now.
