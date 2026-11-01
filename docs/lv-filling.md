# Finite-pressure LV filling

`hemo-sim fill-lv` runs **one second of coupled passive LV filling** through
svMultiPhysics and svZeroDSolver. A prescribed pressure source and finite inlet
resistance drive filling; the native interface returns chamber pressure from
the wall motion. Rust provides pressure, resistance and time-step controls,
retains all native steps and creates a twenty-frame deformation/circuit report.
No Python interpreter is needed at runtime.

This is an idealized research experiment. Its parameters are chosen synthetic
values, not independently justified patient parameters. It covers filling,
without active contraction, ejection, valves or electrical activation.
**Temporal acceptance remains failed**: four of five declared refinement checks
pass; the velocity reduction ratio is 0.706 against a limit of 0.70.

## Run

Build Heart and supply trusted Linux native dependencies. These paths match the
local builds; the output directory must be new:

```sh
cargo build -p hemo-sim --release --locked --offline
target/release/hemo-sim fill-lv \
  --solver ../validation/svmultiphysics-source-build-v1/build/bin/svmultiphysics \
  --case-dir examples/svmultiphysics-lv-coupled \
  --runtime-prefix ../validation/svmultiphysics-image/inspect/openmpi \
  --library-dir ../validation/svmultiphysics-image/inspect/openmpi/lib \
  --library-dir ../validation/vtk-install-4f02ae8/lib \
  --build-record ../validation/svmultiphysics-source-build-v1/build.json \
  --zero-d-library ../validation/svzerod-native-interface-build-v2/build/libsvzero_interface.so \
  --zero-d-build-record ../validation/svzerod-native-interface-build-v2/build.json \
  --output /tmp/heart-lv-filling
```

Open `/tmp/heart-lv-filling/index.html`. Change one or more controls on a new run:

| Option | Default | Software bounds |
| --- | --- | --- |
| `--source-pressure-pa` | 1,000 Pa | 500–2,000 Pa |
| `--resistance-pa-s-m3` | 20,000,000 Pa·s/m³ | 10,000,000–50,000,000 Pa·s/m³ |
| `--time-step` | 0.01 s | 0.01, 0.005 or 0.0025 s |

These bounds limit experiments; they do not establish physiological validity or
acceptance across every parameter combination. A native warning or failure
produces a failed receipt. Resource limits and trusted-code requirements are
the same as for the [coupled startup runner](lv-coupling.md).

The source ramps linearly from zero to the selected pressure in 0.1 seconds and
then holds it. Duration is fixed at one second. Native output is retained every
step: 100, 200 or 400 frames; the page displays twenty evenly spaced frames.
`circuit.json` includes every native circuit state in SI units, with both the
raw native time label and its explicitly mapped step-end time.

## Input and solver contracts

The [pinned coupled LV geometry/material case](lv-coupling.md) remains the
starting point: 618 vertices, 1,977 tetrahedra, fixed base and isotropic
NeoHookean/ST91 tissue with E = 10 kPa. Originals remain under `original-case/`.
Effective inputs change only the shared-library location, step count/size,
source-pressure values, circuit resistance and two time-table horizons. Those
horizons extend to two seconds so the experiment ends inside the prescribed
interval. The source ramp still ends at 0.1 seconds.

Native CGS pressure is `10 × Pa`, and native resistance is the SI value divided
by 100,000. Mesh/displacement output is metres; velocity remains cm/s and stress
dyne/cm² in raw VTUs. The independent audit converts them explicitly. Numerical
tolerances, the 50-vector Krylov basis and native solver source are unchanged.

Every requested step must finish with a printed nonlinear relative residual
strictly below 1e-9, at least three iterations and at most the original twenty.
**No native linear-solver warning is permitted for this filling command.**
The process receipt remains `completed_unvalidated`; physical checks live in
the separate audit. Hashes and build records bind supplied identities and do
not authenticate dependencies or prove the full runtime loading chain.

## Observed results

All three time grids and two parameter controls completed without native linear
warnings. Independent checks pass for every step's finite fields, positive P1
Jacobian, native output time, deformed endocardial velocity flux and resistor
pressure balance, plus every displayed frame/table value. The
[evidence record](evidence/svmultiphysics-lv-filling-native.json) retains results
and identities, alongside the [exact final default VTU](evidence/svmultiphysics-lv-filling-native-result.vtu).

| Experiment, dt = 0.01 s | Cavity-volume increase | Final LV pressure | Final inlet flow |
| --- | --- | --- | --- |
| Default: 1,000 Pa, R = 2e7 Pa·s/m³ | 33.1638 mL | 501.760 Pa | 24.9120 mL/s |
| Source reduced to 500 Pa | 16.0158 mL | 277.035 Pa | 11.1482 mL/s |
| Resistance increased to 4e7 Pa·s/m³ | 19.4141 mL | 326.577 Pa | 16.8356 mL/s |

These results demonstrate parameter forwarding and the observed response of
this model. They do not establish patient calibration or general material
accuracy. Maximum default displacement at one second is 3.44553 mm.

The volume audit closes the endocardial surface with a fixed planar basal cap,
computes its signed deformed volume, and integrates all endpoint wall/circuit
flows with the trapezoidal rule, including zero initial flow. All basal-ring
displacements/velocities are checked as zero. The predeclared maximum mismatch
is 0.1% of final cavity-volume increase. Observed mismatches are **0.004986%,
0.001247% and 0.0003104%** on the three grids. This checks this case's volume
balance; it does not validate constitutive stresses or medical predictions.

The predeclared temporal study compares full displacement, velocity and Cauchy
stress arrays plus circuit pressure/flow at twenty shared times. Differences
are normalized by the finest trace norm:

| Quantity | Medium–fine difference | Reduction ratio | Declared result |
| --- | --- | --- | --- |
| Displacement | 0.0563% | 0.462 | Pass |
| Velocity | 1.9137% | **0.706** | **Fail**: ratio exceeds 0.70 |
| Cauchy stress | 0.0484% | 0.516 | Pass |
| LV pressure | 0.1030% | 0.503 | Pass |
| LV flow | 0.0501% | 0.503 | Pass |

The fine-difference bounds are 2% for displacement/pressure/flow and 5% for
velocity/stress; all reduction ratios must be at most 0.70. The overall study
remains **failed**. These are observed grid differences, not errors against
independent truth. The earlier prescribed-pressure inflation studies remain
failed as well; a different circuit/loading case does not resolve them.

## Reproduce the development checks

Python/NumPy are used only for independent development audits:

```sh
python3 scripts/run_lv_filling_study.py \
  target/release/hemo-sim \
  ../validation/svmultiphysics-source-build-v1/build/bin/svmultiphysics \
  ../validation/lv-coupled-release-v3 /tmp/new-filling-study --with-controls
python3 scripts/audit_lv_filling.py \
  --run /tmp/new-filling-study/coarse \
  --run /tmp/new-filling-study/medium \
  --run /tmp/new-filling-study/fine \
  --output /tmp/new-filling-study/temporal.json
python3 scripts/test_lv_filling.py /tmp/new-filling-study/coarse
node scripts/test_svmultiphysics_lv_report.js /tmp/new-filling-study/coarse
```

The study currently exits nonzero at the audit step because temporal acceptance
fails. Run the later test commands separately to inspect expected-failure and
corruption controls. A single run can be audited with one `--run` argument.
The audit needs both retained build records. It rejects changed historical
inputs/library, incorrect finite velocity/time in a non-displayed native step,
and changed displayed displacement even after report hashes are rebound.
DOM/canvas stub checks cover data and handlers; browser appearance remains
unverified.

## Original stiff-circuit warnings

The original three-step upstream circuit uses a 1 MPa source and R = 1e10
Pa·s/m³ to approximate prescribed flow. It still emits three initial linear
warnings. Increasing the Krylov basis to 100 retained all three warnings and
took 44.7 seconds; the resource-bounded 200-vector run was killed after 90.2
seconds. The [control evidence](evidence/lv-coupling-krylov-control.json) preserves
both failures. The filling command uses a different, finite-pressure experiment;
it does not change or retrospectively accept those failed linear solves.

Still pending: accepted velocity refinement, spatial refinement and independent
mechanical validation, full filling/ejection cycles, active/anisotropic tissue,
electrical and valve coupling, reviewed patient anatomy/measurements and
validation for each medical application.
