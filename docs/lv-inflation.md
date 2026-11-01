# Native LV inflation experiments

`hemo-sim inflate-lv` runs the pinned idealized passive left ventricle through
a complete one-second pressure ramp, with bounded pressure, stiffness and time
step controls. It produces an offline twenty-frame deformation view and retains
the original inputs, effective inputs, native results, log and execution record.
The feature runs through Rust and native svMultiPhysics without Python at runtime.

**Temporal accuracy is unaccepted.** Both predeclared time-grid studies fail
their reduction gates, and velocity differences remain large. This is a
research experiment runner; it is not a calibrated patient model or medical
application. Full inflation means completing this prescribed ramp, not a
cardiac cycle, contraction or circulation coupling.

## Run an experiment

Build `cargo build --release -p hemo-sim --locked`, then use the
[source-pinned native solver/runtime](svmultiphysics-source-build.md):

```sh
target/release/hemo-sim inflate-lv \
  --solver /path/to/svmultiphysics \
  --case-dir examples/svmultiphysics-lv \
  --runtime-prefix /path/to/openmpi \
  --library-dir /path/to/openmpi/lib \
  --library-dir /path/to/vtk/lib \
  --build-record /path/to/source-build/build.json \
  --end-pressure-pa 1000 --young-modulus-pa 10000 --time-step 0.01 \
  --output /tmp/heart-lv-inflation
```

Open `/tmp/heart-lv-inflation/index.html`. Frame selection, Play/Pause, rotation,
zoom and deformation magnification work with twenty saved times from 0.05 to
1.00 s. The page reports the current model parameters, prescribed pressure,
displacement in metres and reconstructed P1 Jacobian range. It explicitly states
that temporal convergence is unaccepted. Browser appearance is still unverified;
automated checks cover actual data, controls and retained-file links.

| Control | Accepted values |
| --- | --- |
| `--end-pressure-pa` | 250–2,000 Pa; default 1,000 |
| `--young-modulus-pa` | 5,000–20,000 Pa; default 10,000 |
| `--time-step` | 0.01, 0.005, 0.0025 or 0.00125 s; default 0.01 |

These are software admission bounds, not a validated physiological range.
The four time steps produce 100, 200, 400 or 800 native steps. The duration
stays one second and the same twenty output times are retained. The geometry,
nu=0.483333, density=1,000 kg/m³, isotropic NeoHookean/ST91 model, fixed base,
follower pressure and native solver tolerances are unchanged. Arbitrary
geometry, fiber fields and other material laws are not accepted by this command.
The [general static-solid adapter](native-solid.md) is a separate feature.

The original case must match the bundled manifest. The command copies it into
`original-case/` and writes the explicit effective XML/pressure table into
`case/`. Requested Pa values are multiplied by ten for the upstream CGS model;
the [output-unit mapping](svmultiphysics-lv.md#model-and-units) remains explicit.
Every effective input is hashed and rechecked after execution. A supplied build
record must match the executable/source profile. Records and hashes do not
authenticate the executable or certify loaded libraries.

Native execution retains the existing 90 CPU seconds, 120 wall seconds, 8 GiB
address-space and 128 MiB per-file limits. Every native step must also pass the
printed residual check: at least three nonlinear iterations, finite
`min(Ri/R1,Ri/R0) < 1e-9`, and no reported linear-solver failure. Hitting an
iteration cap without that residual is rejected. The viewer requires finite
displacement, fixed mesh correspondence and positive reconstructed element
Jacobians at every saved frame. These are convergence/sanity checks within a
run, not independent physical or medical validation.

## Observed results and remaining failure

The [prospective plan](lv-inflation-plan.md) and
[retained evidence](evidence/lv-inflation-evidence.json) keep both temporal
failures. All four grids finish the ramp and pass input/build/run identity,
printed native residual, saved-time, finite-field and positive-Jacobian checks.
The default experiment's first 0.05 s frame also passes all eight unchanged
upstream startup-reference gates. Its modified-duration receipt is kept distinct
from the [unchanged five-step regression](svmultiphysics-lv.md).

The studies compare full displacement, velocity and Cauchy-stress traces over
618 nodes and twenty shared times. Differences are normalized by the finest
trace's L2 norm. They are not errors against independent physical truth.

| Trace | 10/5/2.5 ms: medium–fine difference | Reduction ratio | 5/2.5/1.25 ms: medium–fine difference | Reduction ratio |
| --- | --- | --- | --- | --- |
| Displacement | 0.630% | 0.969 | 0.576% | 0.914 |
| Velocity | 39.067% | 1.497 | 30.533% | 0.827 |
| Cauchy stress | 0.562% | 1.155 | 0.500% | 0.890 |

Every reduction ratio must be <=0.70; none passes. The fine-difference limits
are 2% displacement and 5% velocity/stress; velocity also fails those limits.
Neither the close displacement values nor successful process exits reverse
these failures. The cause has not been isolated. Differences occur throughout
the ramp. Source inspection confirms that ramp interpolation clamps endpoints,
so periodic endpoint wrapping is not a supported explanation.

Separate default-time-step sensitivity examples complete their run checks:

| Experiment | End pressure | E | Final maximum displacement |
| --- | --- | --- | --- |
| Baseline | 1,000 Pa | 10,000 Pa | 9.107 mm |
| Lower pressure | 500 Pa | 10,000 Pa | 3.437 mm |
| Stiffer material | 1,000 Pa | 20,000 Pa | 3.437 mm |

These model outputs demonstrate controls, not calibrated predictions. Nearly
equal endpoint maxima in the last two cases do not identify pressure versus
stiffness from displacement alone. Temporal and spatial accuracy remain open.

## Reproduce the checks

Individual native experiments need no Python. The optional independent audit
requires NumPy and distinguishes run integrity from temporal acceptance:

```sh
python3 scripts/audit_lv_inflation.py \
  --run /tmp/heart-lv-inflation --output /tmp/heart-lv-run-audit.json
```

For the complete original temporal study, use
`scripts/run_lv_inflation_study.py` with `--heart`, `--solver`, `--runtime-prefix`,
repeated `--library-dir`, `--build-record` and a new `--output` directory. Add
`--with-sensitivity` for the two parameter examples. `--first-time-step 0.005`
reproduces the finer follow-up. The driver writes retained results and returns
nonzero when the scientific study fails. That failure is expected under the
currently observed gates.

Tests cover missing/failed residuals, invalid controls, original/effective input
retention, Pa-to-CGS conversion mistakes, changed displayed values even with
rebound hashes, and actual report interaction logic. The corrected final VTU
download is checked on a fresh full run and by rendering retained native
800-step data. Historical wrapper/parser and prototype report-link defects are
retained in the evidence; their fixes do not change the temporal gates.

Next are targeted diagnostics for the unresolved dynamics, spatial validation,
anisotropic/active tissue, circulation coupling and reviewed anatomical input.
Independent measurements, uncertainty and validation for each medical use
remain requirements of the full suite.
