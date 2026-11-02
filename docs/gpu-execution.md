# GPU execution status

GPU numerical execution remains a requested feature. While device access is
blocked here, delivery prioritizes a supported image-derived cardiac case and
browser/network acceptance of the implemented workbench. The current measured
6.02–8.25% synthetic-LV displacement-trace error is a useful research-release
baseline; the original tighter benchmark failures remain recorded. Further
precision work is separate from delivering the existing modules on the GPU.
The subsequently completed mixed-formulation experiment improves the same trace
errors to 1.68–2.15%; the Rust command now selects that case, with the complete
200-step native run and report independently checked. Patient-specific
and full coupled-heart accuracy remain unfinished.

## Observed environment

The [runtime preflight](evidence/gpu-runtime-preflight.json) detects the AMD
RX 6600 XT / Navi 23 PCI device and the amdgpu kernel driver. This execution
environment has neither `/dev/dri` nor `/dev/kfd`. `vulkaninfo --summary` fails
physical-device enumeration, and the installed OpenCL loader exposes no GPU.
Real GPU execution is therefore unverified and currently blocked here by
device visibility. No software device is accepted as GPU execution.

The preflight is a development diagnostic using Python's standard library:

```sh
python3 scripts/check_gpu_runtime.py /tmp/new-heart-gpu-preflight.json
```

It writes the result even when no GPU is exposed, exits nonzero in that case,
and distinguishes API enumeration from numerical execution. A GPU-enabled
runner is required for hardware tests. The released simulation workflow
remains Rust plus separate native solvers; this diagnostic adds no Python
dependency to that workflow.

## Reuse path

The pinned svMultiPhysics source already provides `PetscLinearAlgebra` and
`petsc_impl.cpp`. Its implementation reads a PETSc configuration file and calls
`KSPSetFromOptions`, `VecSetFromOptions` and `MatSetFromOptions`. Its build accepts
an `SV_PETSC_DIR` installation. The Rust contraction feature currently uses FSILS
on the CPU; the PETSc profiles below are development experiments.

[PETSc's GPU backend documentation](https://petsc.org/release/overview/gpu_roadmap/)
lists AMD support through HIP, OpenCL/ViennaCL and Kokkos. An appropriate driver
and backend must be verified on the actual RX 6600 XT. General AMD support does
not establish compatibility or performance on this machine.

The first integration targets GPU linear solves through this existing interface.
Finite-element assembly initially remains on the CPU; this is a hybrid numerical
execution path. Further assembly offload should follow measured cost. The native
CPU case and original executable remain as the reference.

## Built development profile

The isolated [PETSc 3.26.1 build](evidence/petsc-opencl-build.json) completes with
real double precision, 32-bit indices, OpenCL and ViennaCL enabled. It uses
ViennaCL revision `dc552a8d4bba2bb028a346dc611deea0c67e3eed`, as specified by
PETSc's package configuration, and Khronos OpenCL headers revision
`4ea6df132107e3b4b9407f903204b5522fdffcd6`. Archive hashes and original source
identities are retained. The build verifies that original files stay unchanged.
The same pinned [svMultiPhysics source builds against this installation](evidence/svmultiphysics-petsc-opencl-build.json).

Offline build commands, after obtaining the three archives linked and hashed in
[`build_petsc_opencl.py`](../scripts/build_petsc_opencl.py):

```sh
python3 scripts/build_petsc_opencl.py \
  --petsc-archive /path/to/petsc-3.26.1.tar.gz \
  --viennacl-archive /path/to/viennacl-dc552a8.tar.gz \
  --opencl-headers-archive /path/to/opencl-headers-4ea6df1.tar.gz \
  --mpi-prefix /path/to/openmpi --opencl-library /path/to/libOpenCL.so.1 \
  --output /tmp/new-petsc-build
python3 scripts/build_svmultiphysics_pinned.py \
  /path/to/pinned-svmultiphysics-source /path/to/openmpi /tmp/new-native-build \
  --vtk-prefix /path/to/vtk --petsc-prefix /tmp/new-petsc-build/install
```

The [CPU PETSc startup check](evidence/active-lv-petsc-cpu-startup.json) passes all
seven original upstream field tolerances, native time, positive P1 geometry and
final nonlinear stopping. The current iteration-cap profile takes 7.83 s and ends at a printed relative
residual of 1.685e-11. Two exact native RCS setup notices are retained and
classified separately from unexpected warnings. This one-step check has zero
active tension. The initial corrected-load PETSc CPU cycle was intentionally
stopped after 125 steps with linear warnings/errors. Final printed nonlinear
residuals pass on those retained steps; the failed attempt is retained.
The [iteration-semantics diagnostic](evidence/petsc-iteration-semantics.json)
shows that FSILS counts restart cycles while PETSc counts individual Krylov
iterations. The reference run uses up to 2,383 printed iterations; the first
PETSc profile stopped at 1,000. Profile `fsils-restart-cap-v2` translates the
original 1,000 cycles × 100 vectors to 100,000 Krylov iterations, retaining the
separate CPU/wall budgets. Its corrected 200-step CPU cycle now completes in
3,199 s. Every saved step passes finite-field, native time, positive P1 geometry
and final nonlinear stopping checks. Only the two known RCS setup notices
remain. The independent probe comparison gives 1.68% and 2.15% trace errors,
with 1.09 mm and 0.78 mm maximum differences; the original 0.5 mm gates still
fail. This establishes a complete CPU bridge run, with no GPU execution claim.
See the [full-cycle comparison](evidence/active-lv-petsc-cpu-cycle-comparison.json).

The [integration record](evidence/active-lv-petsc-integration.json) retains the
unsuccessful plain-Jacobi attempts. In this pinned bridge, the parsed XML
configuration-file name does not reach PETSc, and XML linear tolerances populate
FSILS fields while PETSc reads separate defaults. The development runner supplies
the bounded options file through PETSc's supported `PETSC_OPTIONS` entry, with
explicit original tolerances/restart, existing native row/column scaling and
modified Gram–Schmidt. The native solver source stays unchanged. Physical XML
values, options, all seven fields and stopping are checked independently.

The bridge also ignores some PETSc error return values. The current profile
sets `-on_error_abort`; a [forced one-iteration control](evidence/petsc-abort-control.json)
exits with SIGABRT before writing any native result. Earlier option profiles and
failed attempts remain identifiable; field and trajectory tolerances stay fixed.

```sh
python3 scripts/run_active_lv_benchmark.py \
  /tmp/new-native-build /path/to/verified-runtime-baseline \
  examples/svmultiphysics-active-lv/mixed-input /tmp/new-petsc-startup \
  --formulation mixed --linear-backend petsc-cpu
python3 scripts/compare_active_lv_mixed_startup.py \
  /tmp/new-petsc-startup /tmp/new-petsc-startup-check.json \
  --linear-backend petsc-cpu
```

On a GPU-enabled session, `--linear-backend petsc-opencl` selects ViennaCL GPU
vectors/matrices and explicitly requests an OpenCL **GPU** device. The runner
records a preflight and refuses launch when no suitable double-precision GPU
is enumerated. It does not substitute a CPU device. The first unguarded OpenCL
attempt here exited 59 with SIGSEGV; its cause is not isolated and its receipt/log
remain retained. The guarded run fails before native launch because no GPU is
visible. Neither result establishes functioning GPU numerical execution.

## Acceptance work

- [x] Verify current PCI hardware, device visibility and available APIs.
- [x] Identify the existing native PETSc integration hooks and supported AMD routes.
- [x] Build an isolated native profile with compiled OpenCL/ViennaCL support and dependency/build identities.
- [x] Reproduce the seven-field CPU PETSc startup, with original numerical limits and retained setup notices.
- [x] Complete the PETSc CPU contraction cycle and independent comparison; retain the failed maximum-error gates.
- [ ] Exercise a real GPU solve and retain device identity and backend logs.
- [ ] Run the same heart case on CPU and GPU; compare observables and stopping status.
- [ ] Record wall time, transfers and memory, with any remaining CPU work explicit.
- [ ] Deliver the GPU profile through the Rust workflow and runnable package.

No GPU simulation, CPU/GPU parity or performance result has been observed yet.

## Remaining accuracy coverage

The current displacement figures measure two probes on one idealized LV
against other published implementations. It is not a single accuracy figure
for every cardiac output. Independent cardiac stress/volume checks, accepted
electrical-mechanical stopping, full valve/circulation coupling and independent
patient-specific calibration/outcome validation remain open. Existing failed
electromechanical stopping and temporal studies stay visible. These limits
define the current research features and the work needed for the full medical goal.
