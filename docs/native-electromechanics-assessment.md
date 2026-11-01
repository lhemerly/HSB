# Native electrical activation and contraction

The existing svMultiPhysics build executes coupled TTP electrophysiology and
Holzapfel–Ogden tissue mechanics with three active-stress models. Its fixed slab
startup reproduces all **13 upstream field gates for all three models**, and the
Regazzoni active-tension calculation agrees independently with the authors'
C++ implementation at every one of **4,305 nodes**.

**General electromechanics delivery remains pending.** All three startup
structural solves miss their requested nonlinear tolerance. A longer 20 ms
Regazzoni diagnostic completes but misses that tolerance at every step. These
are concrete native stopping failures, preserved separately from passing field
regressions and local active-model agreement.

This supports continuing with established native electrophysiology,
constitutive and contraction models. It does not establish a full heartbeat,
spatial/temporal accuracy or medical reliability. The scripts here are
development reproduction/audit tools; delivered runtime orchestration uses
Rust and native solvers.

## Reproduced case

The [upstream slab](https://github.com/SimVascular/svMultiPhysics/tree/100b5ac4ea54e501e7750efb669339c63963fc14/tests/cases/electromechanics/slab)
is pinned to svMultiPhysics revision
`100b5ac4ea54e501e7750efb669339c63963fc14`. It has 4,305 nodes and 3,360 H8
hexahedra, anisotropic electrical conductivity, TTP epicardial cell parameters,
a localized electrical stimulus and a fixed mechanical face. The tissue uses
modified-anisotropy Holzapfel–Ogden mechanics with viscosity. The three
configurations select Nash–Panfilov, Regazzoni RDQ20-MF and Land–Niederer active
stress. Original inputs and reference bytes are identified in the
[case manifest](evidence/svmultiphysics-electromechanics-reference.json).

All three unchanged cases run for **one 1 ms step**, rather than a contraction
cycle. Geometry, connectivity, output time and thirteen point fields match the
upstream references within their original gates: **0 / 172,200 failed
components per model**, or 0 / 516,600 across the three models. Reconstructed
H8 Jacobians are positive at all eight Gauss points in each element.

| Model | Last printed structural relative residual | Requested tolerance | Structural result |
| --- | --- | --- | --- |
| Regazzoni | 1.137e-10 | 1e-12 | Fail, six-iteration cap |
| Nash–Panfilov | 3.041e-10 | 1e-12 | Fail, six-iteration cap |
| Land–Niederer | 5.439e-4 | 1e-12 | Fail, six-iteration cap |

The Regazzoni linear absolute-tolerance controls improve the structural
residual to 1.885e-11 at 1e-16 and 1.871e-11 at 1e-18. Both remain above the
unchanged 1e-12 nonlinear limit. Tightening that setting alone does not resolve
the stopping problem.

The separate Regazzoni duration diagnostic changes only the step count to 20,
retaining a 1 ms step. It completes in approximately 30 seconds locally. **None
of the twenty structural steps meets the requested nonlinear tolerance.**
Finite output, positive sampled Jacobians and process exit zero therefore do
not certify coupled convergence.

The [evidence record](evidence/svmultiphysics-electromechanics-native.json)
retains source/build/run identities, original gate results, failed stopping
checks and controls, with an [exact native Regazzoni output](evidence/svmultiphysics-electromechanics-regazzoni.vtu).

## Measured stopping behavior

A separately identified, observation-only native derivative now records the
assembled force residual before Jacobi scaling, the scaled residual, a direct
sparse `K*x-b` evaluation and the displacement correction. It changes two source
files only by adding observations and file output; it changes no numerical
formula or stopping rule. The [patch](evidence/svmultiphysics-force-observations.patch)
and [seven-control evidence record](evidence/svmultiphysics-electromechanics-force-diagnostic.json)
are retained. The diagnostic binary is **not** admitted as a pristine or
production solver build.

All three unchanged diagnostic outputs are byte-identical to their pristine
native outputs. Turning observations off also leaves the Regazzoni output
byte-identical. The pristine source and binary still match their original build
record. These controls support treating the added measurements as observations
of the original calculation.

| Model | Default final free-force L2 norm (N) | Tight-control final free-force L2 norm (N) | Tight-control final displacement correction (m) |
| --- | --- | --- | --- |
| Regazzoni | 6.601e-15 | 1.064e-15 | 6.707e-20 |
| Nash–Panfilov | 6.690e-15 | 1.052e-15 | 5.485e-20 |
| Land–Niederer | 6.478e-15 | 1.238e-15 | 8.275e-20 |

Each tight control changes the structural iteration cap from 6 to 20 and the
linear absolute tolerance from 1e-14 to 1e-18. The nonlinear tolerance stays at
1e-12. All thirteen reference field gates still pass; **all structural stopping
gates still fail**. Their last printed relative residuals are 1.910e-11,
4.905e-11 and 1.052e-4, respectively.

In the default runs, the final scaled right-hand-side norms are below the linear
absolute tolerance. GMRES returns a zero correction, so later Newton iterations
cannot improve the solution. Tightening that tolerance removes this particular
zero-correction stop, but the assembled force norms then stagnate near 1e-15 N
with the tiny corrections above. Floating-point assembly error is a plausible
remaining limit; its precise source has not been proved. The raw force is
measured from the native assembly, not independently derived continuum balance.
Fixed-face residuals are reported separately and must not be treated as free
force imbalance. The direct and recurrence-based linear residual norms are both
retained, including their small differences near cancellation.

The source also explains the quiet completion: `Integrator.cpp` sets `eq.ok`
when `iteration >= maxIterations`, while `output.cpp` warns only when
`iteration > maxIterations`. Thus a capped, unconverged step can finish with
exit zero and no nonlinear warning. Heart's independent log check continues to
reject these cases. No upstream stopping behavior was patched in this study.

For comparison, [PETSc's standard nonlinear convergence test](https://petsc.org/release/manualpages/SNES/SNESConvergedDefault/)
provides absolute residual, relative residual and solution-step tolerances.
That is a useful design reference for the next solver-status work, rather than
evidence for accepting any particular force threshold here. A revised physical
criterion needs an explicit force/displacement error budget, checks under
refinement and separate reporting of convergence versus iteration exhaustion.

This diagnosis does not need to hold up a bounded research interface: a Rust
activation experiment can expose the three native models, fields and failed
stopping status. Predictive contraction acceptance remains a separate open
milestone.

## Independent local active-stress check

The reference is the authors' [RDQ20-MF C++ implementation](https://github.com/FrancescoRegazzoni/cardiac-activation/tree/26f05df28891df7b3c69f16bb136cdced6b63c4d),
at revision `26f05df28891df7b3c69f16bb136cdced6b63c4d`, associated with the
[Regazzoni–Dedè–Quarteroni model](https://doi.org/10.1371/journal.pcbi.1008294).
Its original source, parameters and MIT license are retained in
[the reference example](../examples/rdq20-reference/), with a
[source manifest](evidence/rdq20-reference-source.json).

The build replaces only the constructor's Boost JSON reader with
nlohmann/json 3.12.0, because Boost headers were unavailable locally. Every
numerical model function remains byte-identical to the pinned original.
Original/effective files, constructor-only patch, compiler command, dependency
profile, binary and logs are hashed. Both implementations use Eigen and the
same time-stepping scheme; this is a separate implementation check with a
shared linear-algebra dependency.

For each native node, the reference advances from the same cold-start state
using native calcium and initial fiber stretch 1 with zero strain rate.
The final overlap factor uses fiber stretch reconstructed from H8 shape
gradients, eight Gauss points and the native displacement, with the same
mass-lumped projection defined by the output contract. Unit conversions are
explicit:

- Native calcium in mM is multiplied by 1,000 to obtain the authors' µM.
- Native time 1 ms becomes 0.001 s.
- Native `a_XB = 22.894 MPa` equals the reference `22,894 kPa`.
- Native tension in MPa is multiplied by 1e6, and reference tension in kPa by
  1e3, to compare Pa.

The largest relative difference is **1.983e-14** across all 4,305 nodes. Total
active tension ranges from 21.4973 to 21.4990 Pa in this first step. All three
directional fields also match the declared 0.7/0.2/0.1 distribution. That
directional distribution is an svMultiPhysics extension of the scalar model;
it is not independent physiological validation of those weights.

The comparison uses `1e-8 Pa + 1e-10 × |reference|` as its arithmetic gate.
Calcium/stress unit mistakes, changed reference source and changed native
tension with a rebound receipt are rejected by focused controls. This validates
the local active-stress calculation for this input. Native calcium is an input
to the comparison, so it does not independently validate electrical propagation,
continuum stress assembly, mechanical stopping or a contraction cycle.

## Reproduce

Fetch and verify the public case in a network-enabled shell, or provide an
existing root matching the manifest. The fetcher limits each transfer's size
and checks all eleven files. The complete cached case and individual approved
curl retrievals were verified here; a fetcher launched through the restricted
Python environment failed DNS resolution, so that complete live-fetch invocation
remains unverified.

```sh
python3 scripts/fetch_electromechanics_case.py /tmp/new-em-inputs
python3 scripts/run_electromechanics_benchmark.py \
  ../validation/svmultiphysics-source-build-v1/build/bin/svmultiphysics \
  ../validation/lv-coupled-release-v3 /tmp/new-em-inputs \
  /tmp/new-em-runs --with-transient
python3 scripts/build_rdq20_reference.py \
  ../validation/svmultiphysics-source-build-v1/source \
  ../validation/nlohmann-json-v3.12.0/single_include /tmp/new-rdq-build
python3 scripts/audit_rdq20_slab.py \
  /tmp/new-em-runs/Regazzoni /tmp/new-rdq-build /tmp/new-rdq-node-audit
python3 scripts/test_electromechanics_reference.py \
  /tmp/new-em-runs /tmp/new-rdq-build /tmp/new-rdq-node-audit
```

The runtime-baseline argument supplies the trusted MPI/VTK paths and retained
native build record. Each case is copied privately, all original/effective
inputs are checked, and run/output/log/build identities are bound. Execution
receipts remain `completed_unvalidated`. The standalone field/stopping
comparator exits nonzero if either reference fields or structural stopping
fails. Native limits are 90 CPU seconds, 120 wall seconds, 8 GiB address space
and 128 MiB per file. These are resource bounds, not privilege isolation.

To reproduce the force diagnostic from an existing verified source/build and
case cache:

```sh
python3 scripts/build_svmp_force_diagnostic.py \
  ../validation/svmultiphysics-source-build-v1/source \
  ../validation/svmultiphysics-source-build-v1/build.json \
  /tmp/new-force-build --jobs 3
python3 scripts/run_svmp_force_diagnostic.py \
  /tmp/new-force-build ../validation/lv-coupled-release-v3 \
  ../validation/electromechanics-slab-preflight-v1/input \
  /tmp/new-force-run --model Regazzoni --iterations 20 --linear-absolute 1e-18
```

The aggregate audit and its corruption controls use the retained validation
directory layout named in their source:

```sh
python3 scripts/audit_svmp_force_floor.py ../validation /tmp/new-force-audit.json
python3 scripts/test_svmp_force_diagnostic.py ../validation
```

Next are a bounded Rust activation-experiment interface with explicit numerical
status, a physically justified stopping contract, and propagation/contraction
comparisons on finer time/spatial grids. A general accepted electromechanics
adapter remains pending. The separate
CEPS tissue package remains available for a later independent solver comparison.
Active tissue is not yet connected to the LV/circulation feature or reviewed
patient anatomy; medical applications remain unvalidated.
