# Published active-ventricle benchmark

The Rust `contract-lv` command uses the existing svMultiPhysics
[active Holzapfel–Ogden LV case](https://github.com/SimVascular/svMultiPhysics/tree/100b5ac4ea54e501e7750efb669339c63963fc14/tests/cases/struct/LV_HolzapfelOgden_active),
associated with case 1A of Aróstica et al.,
[A software benchmark for cardiac elastodynamics](https://doi.org/10.1016/j.cma.2024.117485).
It supplies an idealized ventricular mesh, fiber/sheet directions, anisotropic
tissue, viscosity, Robin support and prescribed pressure/active-tension curves.
The pressure is deliberately nonphysiological. Electrical activation and a
circulation circuit are not part of this case.

All eleven original files are [bundled](../examples/svmultiphysics-active-lv/input/)
and identified by the [source manifest](evidence/svmultiphysics-active-lv-reference.json),
pinned to revision `100b5ac4ea54e501e7750efb669339c63963fc14`.
This avoids rebuilding a ventricular model from scratch or requiring a Python
preparation step for the runtime interface. The native executable and
its MPI/VTK runtime remain separate trusted dependencies.

The geometry has 4,577 vertices and 17,625 linear tetrahedra. Native inputs and
output fields use SI: coordinates/displacement in m, time in s, velocity in m/s
and stress/tension in Pa. Native output serializes coordinates as Float32;
geometry admission and P1 gradients use the original Float64 mesh coordinates.

## Observed startup

The unchanged one-step case runs through the source-pinned native solver and
converges after three iterations. Its final printed relative residual is
3.642e-11 against 1e-9. All **eight upstream field gates pass**, with zero
failed components, and native time is exactly 0.001 s. The tolerance values and
tested fields come from the pinned upstream `conftest.py` and `test_struct.py`;
their duplicate Jacobian entry is evaluated once.

The [startup record](evidence/active-lv-startup-native.json) binds original
inputs, native build/run identity and comparison. Active tension is still zero
at this first step. This proves a startup regression, not contraction dynamics.
The bounded Rust mesh decoder also accepts this mesh and reproduces the native
cell ordering and Float32 coordinate serialization.

## Independent cycle comparison

The authors' [published dataset](https://zenodo.org/records/14260459) includes
displacement trajectories from multiple implementations. Its ZIP is
23,180,741,494 bytes. HTTP range retrieval recovered the central directory and
small time-curve files without downloading the complete archive. Content ranges,
local hashes and individual ZIP CRCs are checked; the published whole-archive
MD5 is **not verified**. The [range manifest](evidence/cardiac-benchmark-reference-ranges.json)
records that boundary.

The decoder permits only the required NumPy numeric reconstruction helpers,
rejects arbitrary pickle globals/external references, bounds values and shapes,
and writes numeric JSON. It never extracts ZIP paths. Positive numeric fixtures
and rejection controls for arbitrary globals, object scalars, nonfinite arrays
and oversized arrays pass.

The [comparison protocol](evidence/active-lv-comparison-protocol.json) selects
eight other solver groups, excluding all SimVascular variants. It uses their
componentwise median at 99 exact shared times from 0.01 to 0.99 s. Endpoints
are excluded because some supplied curves use 0.001/0.999 instead of 0/1 s.
P1 interpolation samples both published probe coordinates, with no nearest-node
substitution or time adjustment. The declared per-probe comparison limits are
5% relative vector-trace L2 and 0.5 mm maximum vector difference. Inter-solver
envelopes are descriptive and do not represent measurement uncertainty.

The one-second default run completed through Rust: 200 native steps at 5 ms,
20 displayed deformation frames, no native warnings and all final printed
nonlinear residuals below 1e-9. All 200 native VTUs are byte-identical to a
separate development run. Every step has finite selected fields, correct native
time and positive reconstructed P1 Jacobians (minimum 0.560589). All displayed
coordinates, displacement values, loading samples, displacement maxima and
Jacobian ranges were independently checked against the native inputs/outputs.
Canvas/DOM controls pass a Node test; actual browser appearance is unverified.

**Independent displacement comparison fails.** At p0/p1 the relative trace L2
errors are 8.94%/9.75% and maximum vector differences are 6.88/4.37 mm. Both
exceed the declared limits. The [Rust-run comparison](evidence/active-lv-rust-cycle-comparison.json)
retains the complete trajectories, native-output hashes and failed gates.
The [delivery record](evidence/active-lv-feature.json) binds the observed runner,
execution record and report checks. This is a delivered research experiment
runner; predictive contraction accuracy is unaccepted. The original-load 1 ms run was intentionally stopped after 299 steps when a
loading-table error was confirmed; its partial data and stop reason are retained.
It provides no full-cycle or refinement acceptance.
Temporal/spatial refinement, electrical/circuit coupling and medical validation
remain open.

## Loading-table correction

The [loading audit](evidence/active-lv-loading-reference.json) identified an
upstream input error independently of any displacement fit. At 0.160 s the
original tension table supplies 2,218.885 Pa even though the published activation
function is negative and the initial tension is zero; the exact tension must
still be zero. The largest original tension error is about 6,004 Pa. Re-running
the pinned upstream generator's default RK45 calculation reproduces its tension
table to within 0.0000005 Pa, the precision of the supplied six-decimal file.
Changing the tissue step cannot repair this input.

The correction uses the same published loading equations and parameters, solved
with existing SciPy DOP853 at controlled tolerances and a 0.25 ms maximum step.
Radau at a separate 0.5 ms maximum step and the independent
[benchmark author's equations](https://github.com/finsberg/cardiac_benchmark/tree/c7d2d1ba6d680627dc465598dbf6b0363a75d604/src/cardiac_benchmark)
agree on all 1,001 samples within 0.000003 Pa. The declared loading check is
0.0001 Pa. Pressure changes by at most 79.574 Pa. These checks accept the
prescribed input curves only; native displacement accuracy remains separate.
The original inputs and failed full-cycle comparison remain unchanged.

`--loading-profile published-ode` selects the [bundled corrected tables](../examples/svmultiphysics-active-lv/published-loads/)
in Rust before applying any amplitude scales. The default remains `upstream`
for the original regression. The selected profile and loading-reference hash
are retained in the execution record. Input preparation and every scaled row
are checked. The corrected 5 ms full cycle completed in 1,369 s. All 200
native time/finite-field/positive-geometry checks pass, all final printed
residuals meet 1e-9 and no native warnings occur. Minimum reconstructed P1
Jacobian is 0.562653. The [complete comparison](evidence/active-lv-corrected-coarse-comparison.json)
**still fails**: relative trace errors are 6.02%/8.25% and maximum differences
are 3.21/3.39 mm, both peaking at 0.60 s during relaxation. The loading correction
helps early contraction but does not resolve the complete dynamic discrepancy.
The original eight-group comparison and its limits are unchanged.

At the previously failing 0.2 s diagnostic time, the corrected 5 ms run reduces
probe errors from 6.88/4.37 mm to 1.07/0.38 mm. The corrected 1 ms run reaches
[0.543/0.201 mm at that time](evidence/active-lv-corrected-fine-partial-diagnostic.json);
p0 still exceeds 0.5 mm. That finer diagnostic stopped at 0.65 s as planned, retaining 650 native
outputs. Native exit is zero; the original full-run wrapper records failure
because step 651 is intentionally absent. The [completed diagnostic](evidence/active-lv-corrected-fine-relaxation-diagnostic.json)
retains that distinction and all observed stopping records: final residuals
meet 1e-9 on all 650 steps, without warnings. At 0.60 s the errors remain
2.99/3.22 mm, versus 3.21/3.39 mm on the coarse grid. Finer time integration
alone therefore does not resolve this observed relaxation discrepancy. Only
three diagnostic times are compared here; the complete 99-time fine trace,
all-step geometry/field audit and formal temporal-refinement acceptance are
not claimed.

The reproducible development preparation requires NumPy, SciPy 1.16.3 and the
three exact upstream source files named and hash-checked by the script:

```sh
python3 scripts/prepare_active_lv_loading_reference.py \
  /path/to/verified-loading-source \
  examples/svmultiphysics-active-lv/input /tmp/new-loading-reference
```

The runtime feature uses fixed bundled tables and needs no SciPy or Python.

## Existing mixed formulation assessment

The same pinned suite also provides the original
[mixed displacement-pressure active-LV case](https://github.com/SimVascular/svMultiPhysics/tree/100b5ac4ea54e501e7750efb669339c63963fc14/tests/cases/ustruct/LV_HolzapfelOgden_active).
Its [eleven inputs](../examples/svmultiphysics-active-lv/mixed-input/) are bundled
under a separate [identity manifest](evidence/svmultiphysics-active-lv-mixed-reference.json).
The mesh, fibers, surfaces, loading tables and upstream README are byte-identical
to the displacement case. Differences are the original equation configuration
and native reference: `ustruct`, pressure output, and the upstream momentum and
continuity stabilization coefficients of 1e-5. Material, support and loading
parameters are unchanged. This reuses another existing formulation rather than
introducing a new constitutive solver or fitting parameters to the curves.

The unchanged original startup completes in 7.93 s. All **seven** pinned upstream
`test_ustruct.py` field gates pass with zero failed components, including pressure,
and native time is 0.001 s. Coordinates/connectivity match the native reference;
reconstructed P1 Jacobians are positive (0.999984–1.000003). The final printed
relative residual is 1.684e-11 after six iterations, below 1e-9; no warnings occur.
The [verification record](evidence/active-lv-mixed-startup-native.json) and
[source-derived test protocol](evidence/active-lv-mixed-startup-protocol.json)
bind the exact case, reference, test-source identities and tolerances. Active
tension is still zero; startup does not accept contraction dynamics.

A complete corrected-load mixed experiment finishes all 200 steps at 5 ms in
3,235.53 s. The [full-cycle comparison](evidence/active-lv-mixed-corrected-coarse-comparison.json)
uses the same eight independent groups, 99 shared times and unchanged gates.
Relative displacement-trace errors are **1.68% / 2.15%**, with maximum differences
**1.089 / 0.784 mm**. Both relative errors pass the original 5% limit; both maximum
errors still exceed 0.5 mm, so the combined trajectory gate remains failed.
All 200 native steps pass final printed residual, time, finite-field and positive
P1-geometry checks; the minimum reconstructed Jacobian is 0.484995. No native
warnings occur. This is a full-cycle improvement over the corrected displacement
case without fitting material/loading parameters. The earlier
[0.2 s diagnostic](evidence/active-lv-mixed-partial-diagnostic.json) remains retained.
Its development bounds were 3,600 CPU seconds, 3,900 wall seconds, 8 GiB address
space and 128 MiB per file. This comparison does not establish independent
stress/volume, mesh convergence or patient accuracy.
The Rust `contract-lv --formulation mixed` option now admits this separately
pinned case. The complete Rust/native run finishes in 3,147.01 s. All 200 native outputs
match the development run byte for byte; all-step field/time/geometry and
final printed residual checks pass without native warnings. The
[actual Rust comparison](evidence/active-lv-mixed-rust-comparison.json) has
the same 1.68%/2.15% errors and failed 0.5 mm limits. Its twenty-frame report
and all 21 pressure–volume samples pass an
[independent audit](evidence/active-lv-mixed-rust-pressure-volume-audit.json).

```sh
python3 scripts/run_active_lv_benchmark.py \
  ../validation/svmultiphysics-source-build-v1 \
  ../validation/lv-coupled-release-v3 \
  examples/svmultiphysics-active-lv/mixed-input /tmp/new-mixed-active-lv \
  --formulation mixed --steps 200 --loading-profile published-ode
```

## Run the Rust feature

```sh
cargo build --release -p hemo-sim --locked
target/release/hemo-sim contract-lv \
  --solver /path/to/svmultiphysics \
  --build-record /path/to/verified-build.json \
  --case-dir examples/svmultiphysics-active-lv/input \
  --runtime-prefix /path/to/openmpi \
  --library-dir /path/to/openmpi/lib \
  --library-dir /path/to/vtk/lib \
  --output /tmp/new-heart-contraction
```

Open `/tmp/new-heart-contraction/index.html`. The destination must be new.
`--active-scale 0..1.5` and `--pressure-scale 0.5..1.5` scale the supplied loading
tables; both default to 1. Their times, fiber/sheet fields, material and supports
remain fixed. Native loading uses the upstream Fourier representation; the view
labels its displayed table samples explicitly. Waveform scaling is checked on
all 1,001 rows; changed-load contraction runs have not yet been observed.
`--loading-profile upstream|published-ode` chooses original or corrected loading.
`--formulation displacement|mixed` selects the corresponding pinned case; the
default remains displacement. To run the improved mixed experiment, use
`--formulation mixed --loading-profile published-ode` and set `--case-dir` to
`examples/svmultiphysics-active-lv/mixed-input`. A mismatched case is rejected
before execution. The receipt and report record the selected formulation.
`--time-step 0.001` selects the original finer grid. Only 5 ms full-cycle Rust
execution is verified so far. The default run took about 23 minutes on this
machine; timing and accuracy are not guaranteed on other machines.

No Python interpreter is required by the feature. Python scripts perform
separate development audits and reference-data preparation. A matching pinned
source-build record is required. Inputs, original/effective copies, executable
identity, solver logs, native outputs and the report are retained. CPU/wall
limits for displacement are 1,800/2,100 s at 5 ms and 5,400/5,700 s at 1 ms; mixed
uses 3,600/3,900 s and 10,800/11,100 s respectively. Address space is 8 GiB
and individual files are limited to 128 MiB. These bounds are not isolation.
A process can complete while its numerical or independent accuracy gates fail.

## Pressure–volume output

The contraction report now includes a pressure–volume path and downloadable
`pressure-volume.json` / `pressure-volume.csv`, containing the initial state and
twenty displayed frames. Each frame also reports cavity volume in m³; the plot
uses mL and kPa. Magnifying deformation in the view does not change these data.
The time-ordered path does not force its endpoints to close.

Volume uses the original endocardial faces, oriented from the admitted tissue
boundary and closed with a fan through the **current basal-ring centroid**.
The active case has 32 ring vertices. This explicitly defines the virtual basal
closure even when the moving ring is nonplanar. A fixed-base closure would be
inappropriate for this Robin-supported model. This is a geometric research
quantity; the chosen closure is not an anatomical valve plane.

Analytical open-cube controls pass unit volume, rigid translation, affine volume
scaling and a nonplanar opening. Inconsistent face orientation and duplicate
faces are rejected. On the retained full default native run, all twenty frames
and all 21 exported/plotted samples pass the [independent audit](evidence/active-lv-pressure-volume-audit.json).
That audit evaluates an origin-zero closed-surface sum with every cap triangle
included, checks native displacement/time, the original pressure table, CSV and
actual SVG coordinates. Maximum numerical volume difference is 5.15e-19 m³.
The undeformed cavity is 167.518 mL; the sampled original-run range is
84.770–170.147 mL. These are outputs of the original synthetic benchmark, whose
loading error and failed independent displacement comparison remain retained.
The retained mixed cycle also passes an [independent report audit](evidence/active-lv-mixed-pressure-volume-audit.json): all twenty frames and 21 samples, maximum volume difference 4.61e-19 m³, sampled range 83.106–170.604 mL. These checks verify report arithmetic; independent physical volume accuracy remains open.
Node checks frame/play/rotation/zoom and pressure–volume exports; browser visual
appearance is unverified. No stroke volume, ejection fraction, pump work,
circulation-driven cycle or medical acceptance is inferred from this path.

## Moving-base coupling requirement

The [corrected-run cavity-flux diagnostic](evidence/active-lv-moving-cap-flux-diagnostic.json)
checks all twenty displayed native velocity/displacement states against the
geometric directional derivative of the declared cavity volume. Endocardial
wall flux plus moving-cap flux matches that derivative within 2.8e-13 m³/s.
The virtual-cap flux has an L2 norm about 80% of the closed-surface flux norm;
it cannot be omitted from this closure's storage accounting. This is a
geometric identity, not time-integrated conservation or a clinically reviewed
valve-plane definition. The fixed-base passive filling interface cannot be
assumed to provide a complete active moving-base exchange contract. Active
circulation coupling must define relative port flow, basal motion and storage
consistently and test their balance before acceptance.

The corrected full-cycle [pressure–volume report audit](evidence/active-lv-corrected-pressure-volume-audit.json)
also passes all twenty frames and 21 CSV/JSON/SVG samples. This accepts output
arithmetic while the trajectory comparison remains failed.

## Reproduce the development run

```sh
python3 scripts/run_active_lv_benchmark.py \
  ../validation/svmultiphysics-source-build-v1 \
  ../validation/lv-coupled-release-v3 \
  examples/svmultiphysics-active-lv/input /tmp/new-active-lv-startup
# Add --steps 200 for the one-second 5ms experiment,
# or --steps 1000 for the original 1ms time grid.
# Add --loading-profile published-ode for the corrected loading experiment.
```

The runtime baseline supplies trusted local MPI/VTK paths. Original/effective
inputs, solver/build identity, all native outputs, logs and a receipt are
retained. Full-cycle CPU/wall bounds follow the grid-dependent values above; at least
8 GB free disk is required by the development launcher. These
are computation bounds, not process isolation or physical acceptance.
